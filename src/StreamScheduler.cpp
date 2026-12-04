//
//  StreamScheduler.cpp
//  ultraP
//

#include "StreamScheduler.hpp"
#include "ultra.hpp"

#include <algorithm>
#include <chrono>
#include <cmath>
#include <thread>

namespace {

// Waits on cv for pred, adding the seconds waited to total.
template <class Pred>
void TimedWait(std::condition_variable &cv, std::unique_lock<std::mutex> &lk,
               double &total, Pred pred) {
  if (pred())
    return;
  auto t0 = std::chrono::steady_clock::now();
  cv.wait(lk, pred);
  total += std::chrono::duration<double>(std::chrono::steady_clock::now() - t0)
               .count();
}

double Seconds(std::chrono::steady_clock::time_point since) {
  return std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                       since)
      .count();
}

} // namespace

const size_t StreamScheduler::NOT_READING;

// One stream analysing a chunk and what it goes on into. Every method runs
// under the scheduler's lock (held by lk), which it releases only to feed
// the stream and to work with it.
class StreamScheduler::ChunkRun {
public:
  ChunkRun(StreamScheduler *sched, Chunk *own, SequenceStream &stream,
           size_t me, std::unique_lock<std::mutex> &lk)
      : sched(sched), own(own), stream(stream), me(me), lk(lk), cur(own) {}

  void Run();

private:
  StreamScheduler *sched;
  Chunk *own;
  SequenceStream &stream;
  size_t me;
  std::unique_lock<std::mutex> &lk;

  Chunk *cur;                     // the chunk whose windows are being fed
  bool owning = true;             // this stream owns cur's windows
  size_t window = 0;              // window of cur being fed
  unsigned long windowOffset = 0; // symbols of it already fed
  unsigned long long symbolsFed = 0;
  bool released = false; // the repeats were released (own start final)

  void FeedTo(unsigned long upto);
  void WindowDone();
  bool WaitWindow(Chunk *c);
  void MoveTo(Chunk *c);
  void Release();
  // Goes on into next checking whether the two can be stitched; true when
  // they were (next is resolved, the stream is done).
  bool StitchTo(Chunk *next);
  void TakeOver(Chunk *next);
  void Finish();
};

// Feeds window window of cur up to (not including) its symbol upto.
void StreamScheduler::ChunkRun::FeedTo(unsigned long upto) {
  SequenceWindow *w = cur->windows[window];
  if (windowOffset >= upto || own->cancelled)
    return;
  Chunk *c = cur;
  const size_t k = window;
  ++c->inUse[k];
  if (cur != own)
    (owning ? sched->stats.symbolsForeign : sched->stats.symbolsExtended) +=
        upto - windowOffset;
  symbolsFed += upto - windowOffset;
  lk.unlock();
  stream.Feed(w->seq + windowOffset, upto - windowOffset);
  lk.lock();
  --c->inUse[k];
  sched->TryRelease(c);
  windowOffset = upto;
  // Its start became final meanwhile: its repeats can be extracted.
  if (!released && own->startFinal && !own->cancelled)
    Release();
}

// Window window of cur is fed completely.
void StreamScheduler::ChunkRun::WindowDone() {
  if (owning && !own->cancelled) {
    cur->ownerFed = window + 1;
    sched->TryRelease(cur);
  }
  ++window;
  windowOffset = 0;
}

// Waits for window window of c; false when c has no more (or the stream was
// overtaken).
bool StreamScheduler::ChunkRun::WaitWindow(Chunk *c) {
  TimedWait(sched->changed, lk, sched->stats.waitWindow, [&]() {
    return own->cancelled || window < c->windows.size() || c->complete;
  });
  return !own->cancelled && window < c->windows.size();
}

void StreamScheduler::ChunkRun::MoveTo(Chunk *c) {
  cur = c;
  window = 0;
  windowOffset = 0;
  sched->reading[me] = c->index;
  sched->changed.notify_all();
}

// own's start is final: its repeats after the stitch are its own.
void StreamScheduler::ChunkRun::Release() {
  released = true;
  const bool trim = own->hasStitch;
  const unsigned long stitch = own->stitch;
  const bool openAtStitch = own->stitchRow != 0;
  lk.unlock();
  stream.Settle(trim, stitch, openAtStitch);
  lk.lock();
}

bool StreamScheduler::ChunkRun::StitchTo(Chunk *next) {
  owning = false;
  // The walk's columns by the sparse kernel (see SequenceStream::BeginWalk),
  // which works alone: the stream's team is closed meanwhile, so that idle
  // threads wait rather than spin on cores the walks could use.
  ColumnTeam *team = sched->teams[me];
  if (team != nullptr) {
    lk.unlock();
    team->Close();
    lk.lock();
  }
  stream.BeginWalk();
  struct WalkEnd {
    SequenceStream &s;
    ColumnTeam *team;
    std::condition_variable &changed;
    ~WalkEnd() {
      s.EndWalk();
      if (team != nullptr) {
        team->Open();
        changed.notify_all(); // it can be helped again (TeamToHelp)
      }
    }
  } walkEnd{stream, team, sched->changed};
  // It stitches at the latest cell, past next's warm-up, that both streams
  // settle: this stream's best path into it, next's out of it (see
  // SequenceStream::SettledCell). Until there is one it goes on, looking
  // again after a step. A look costs about as much as computing lookColumns
  // columns (both measured); with a step s, a walk of W columns takes W / s
  // looks and overshoots by s / 2 on average, so s = sqrt(2 W lookColumns)
  // is best, W taken as the walk so far (and at least the columns a stream
  // keeps before a commit).
  const unsigned long minCoord = next->start + sched->coldStart;
  unsigned long target = minCoord + 1;
  double feedSeconds = 0, feedSymbols = 0;
  while (WaitWindow(next)) {
    SequenceWindow *w = next->windows[window];
    unsigned long upto = w->length;
    if (target >= w->start && target < w->start + w->length)
      upto = std::max(windowOffset + 1, target - w->start);
    const unsigned long before = windowOffset;
    auto t0 = std::chrono::steady_clock::now();
    FeedTo(upto);
    feedSeconds += Seconds(t0);
    feedSymbols += (double)(windowOffset - before);
    if (windowOffset == w->length)
      WindowDone();
    if (own->cancelled)
      return false;
    const unsigned long at = stream.NextCoordinate(); // after the last fed
    if (at < target)
      continue;
    SequenceStream *theirs = next->stream;
    // A stream that is not ahead has nothing to stitch to: take it over.
    if (next->cancelled || theirs == nullptr || theirs->ComputedEnd() < at)
      return false;
    ++sched->stats.checks;
    unsigned long stitch = 0;
    int stitchRow = 0;
    double delta = 0;
    bool ok = false;
    own->looking = true;
    lk.unlock();
    auto lookStart = std::chrono::steady_clock::now();
    // The latest cell this stream settles from its last columns (so the path
    // of one run over the whole sequence goes through it too) that a commit
    // of next settled as well.
    unsigned long c = 0;
    int row = 0;
    double ourScore = 0;
    const unsigned long first = stream.SettleFrom(minCoord);
    std::vector<int> theirRows;
    std::vector<double> theirScores;
    bool cell = at > first &&
                theirs->CommittedSettled(first, at - first, theirRows,
                                         theirScores) &&
                stream.SettledCell(first, theirRows, c, row, ourScore);
    if (cell) {
      delta = theirScores[c - first] - ourScore;
      ok = stream.StitchAt(c, row, stitch, stitchRow);
    }
    const double lookSeconds = Seconds(lookStart);
    lk.lock();
    own->looking = false;
    sched->changed.notify_all();
    if (own->cancelled)
      return false;
    if (ok) {
      ++sched->stats.coupled;
      next->hasStitch = true;
      next->stitch = stitch;
      next->stitchRow = stitchRow;
      next->delta = delta;
      sched->Resolve(next, own);
      return true;
    }
    const double lookColumns =
        feedSymbols > 0 && feedSeconds > 0
            ? lookSeconds / (feedSeconds / feedSymbols)
            : 0;
    const double walked = (double)(at - next->start);
    const unsigned long step = std::max(
        sched->minCheckStep, (unsigned long)std::sqrt(2 * walked * lookColumns));
    target = at + step;
  }
  return false;
}

// Goes on as next's owner from where this stream is in it.
void StreamScheduler::ChunkRun::TakeOver(Chunk *next) {
  ++sched->stats.takenOver;
  next->cancelled = true;
  next->settled.store(true, std::memory_order_release);
  // At once, under the same lock: the wait below releases it, and a stream
  // that absorbs next meanwhile (it is cancelled) must not make final what
  // next's stream resolved (it would give back windows still to be read).
  sched->Revoke(next);
  next->state = ChunkState::Absorbed;
  next->ownerFed = 0;
  // Its stream may be looking at the stream after it, which this one may
  // stitch to and make final (that stream is then reused, or destroyed).
  TimedWait(sched->changed, lk, sched->stats.waitNext,
            [&]() { return !next->looking; });
  if (own->cancelled) {
    // Overtaken meanwhile: own's start is not this stream's, so neither is
    // next's. The stream that overtook it absorbs next when it gets there;
    // resolving next here would leave it depending on a revoked chunk.
    return;
  }
  next->ownerFed = window;
  sched->Resolve(next, own);
  owning = true;
}

void StreamScheduler::ChunkRun::Run() {
  sched->reading[me] = own->index;
  sched->changed.notify_all(); // it can be helped (TeamToHelp)
  own->stream = &stream;
  const bool final = own->startFinal;
  lk.unlock();
  stream.Begin(own->name, own->seqID, own->start);
  if (!final) {
    // Until its start is final: the stream before may stitch to it
    stream.BeginProvisional();
  }
  lk.lock();
  released = final;

  while (!own->cancelled) {
    if (WaitWindow(cur)) {
      FeedTo(cur->windows[window]->length);
      if (!own->cancelled)
        WindowDone();
      continue;
    }
    if (own->cancelled)
      break;
    // cur is complete and fed
    if (cur->lastInSeq) {
      lk.unlock();
      stream.End();
      lk.lock();
      break;
    }
    // What this stream does from here on holds only if own's start turns out
    // final (see Resolve and Revoke).
    TimedWait(sched->changed, lk, sched->stats.waitNext,
              [&]() { return own->cancelled || cur->next != nullptr; });
    if (own->cancelled)
      break;
    Chunk *next = cur->next;
    MoveTo(next);
    // A chunk nobody runs (or whose stream was overtaken) is taken as is.
    if (next->cancelled && next->looking) {
      // Overtaken, and its stream still looking at the one after it (see
      // TakeOver)
      TimedWait(sched->changed, lk, sched->stats.waitNext,
                [&]() { return own->cancelled || !next->looking; });
      if (own->cancelled)
        break;
    }
    if (next->state != ChunkState::Running || next->cancelled) {
      next->state = ChunkState::Absorbed;
      next->ownerFed = 0;
      sched->Resolve(next, own);
      ++sched->stats.absorbed;
      continue;
    }
    if (StitchTo(next))
      break; // the rest is next's
    if (own->cancelled)
      break;
    TakeOver(next);
  }
  Finish();
}

// The stream is done: once its start is final, its repeats are extracted
// and a repeat open at its stitch is joined with the stream before's part.
void StreamScheduler::ChunkRun::Finish() {
  sched->reading[me] = NOT_READING;
  // Until its start is final (the streams before are still stitching),
  // it helps the streams that run compute their columns.
  while (!own->cancelled && !own->startFinal) {
    size_t help = sched->workers;
    TimedWait(sched->changed, lk, sched->stats.waitFinal, [&]() {
      return own->cancelled || own->startFinal ||
             (help = sched->TeamToHelp()) != sched->workers;
    });
    if (help != sched->workers)
      sched->HelpTeam(help, lk, &own->settled);
  }
  if (!own->cancelled && !released)
    Release();
  const bool cancelled = own->cancelled;
  std::vector<RepeatRegion *> out;
  SequenceStream::Ends ends;
  lk.unlock();
  stream.TakeRepeats(out);
  if (!cancelled)
    stream.TakeEnds(ends);
  lk.lock();

  if (cancelled) {
    sched->stats.symbolsWasted += symbolsFed;
    for (auto r : out)
      delete r;
    own->stream = nullptr;
    own->tailReady = true;
    own->finished = true;
    sched->changed.notify_all();
    return;
  }

  // The part of a repeat open at the stitch that is the stream before's
  SequenceStream::Path carry;
  bool carried = false;
  if (own->hasStitch) {
    Chunk *pred = own->dependsOn;
    TimedWait(sched->changed, lk, sched->stats.waitFinal,
              [&]() { return pred->tailReady; });
    if (pred->tailOpen) {
      carry = std::move(pred->tail);
      carried = true;
      pred->tail = SequenceStream::Path();
      pred->tailOpen = false;
    }
  }
  if (ends.hadHead && !carried)
    ++sched->stats.headsWithoutTail;
  const double delta = own->delta;
  lk.unlock();
  std::vector<RepeatRegion *> joined;
  SequenceStream::Path tail;
  bool tailOpen = ends.tailOpen;
  if (carried || ends.hadHead) {
    if (carried) {
      // In this stream's scores
      carry.scoreBefore += delta;
      for (double &v : carry.score)
        v += delta;
      carry.seq.insert(carry.seq.end(), ends.head.seq.begin(),
                       ends.head.seq.end());
      carry.trace.insert(carry.trace.end(), ends.head.trace.begin(),
                         ends.head.trace.end());
      carry.score.insert(carry.score.end(), ends.head.score.begin(),
                         ends.head.score.end());
    } else {
      carry = std::move(ends.head);
    }
    if (ends.hadHead && !ends.headClosed) {
      // It goes on past this stream too
      tail = std::move(carry);
      tailOpen = true;
      carry = SequenceStream::Path();
    } else {
      tail = std::move(ends.tail);
    }
  } else {
    tail = std::move(ends.tail);
  }
  // The next chunk can go on with the open repeat before this one builds
  // the repeat it closed.
  lk.lock();
  own->tail = std::move(tail);
  own->tailOpen = tailOpen;
  own->tailReady = true;
  sched->changed.notify_all();
  lk.unlock();
  if (!carry.seq.empty())
    stream.BuildRepeats(carry, joined);
  lk.lock();
  joined.insert(joined.end(), out.begin(), out.end());
  own->repeats = std::move(joined);
  own->stream = nullptr;
  own->finished = true;
  sched->changed.notify_all();
}

StreamScheduler::StreamScheduler(Ultra *u) {
  ultra = u;
  settings = u->settings;
  reader = u->reader;
  workers = (size_t)u->numberOfThreads;
  reading.assign(workers, NOT_READING);
  teams.assign(workers, nullptr);
  helping.assign(workers, 0);
  Plan();
}

// Chunk length (as Settings::plan_threads chose from the length of the
// input, or else about STREAM_CHUNK_CELLS of work) and read horizon: windows
// are read for at most `horizon` chunks past the first one a stream is still
// reading, which the reader's pool holds with a free chunk's worth to spare
// (Settings::stream_pool_windows).
void StreamScheduler::Plan() {
  chunkWindows = (size_t)settings->stream_chunk_windows();
  growChunks = settings->stream_chunk == 0 && workers > 1;
  horizon = Settings::stream_horizon_chunks(workers);
  stats.chunkSymbols = (unsigned long long)chunkWindows * reader->maxSeqLength;

  const long long p = (long long)settings->max_period;
  const long long ins = (long long)settings->max_insert;
  const long long del = (long long)settings->max_delete;
  coldStart = StreamColdStart(p, ins, del);
  minCheckStep = (unsigned long)StreamKeepColumns(p, ins, del);
}

// The windows of the next chunk. Planned, every chunk has chunkWindows.
// Otherwise a chunk has about 1 / workers of the windows of its sequence
// read before it (from STREAM_MIN_CHUNK_WINDOWS up to chunkWindows): the
// first chunks give every thread work at once, and on a sequence shorter
// than workers chunks of chunkWindows the last ones are still about a
// thread's share of it, instead of leaving most threads idle. Each boundary
// costs a little (see StreamScheduler.hpp), and there are about workers
// times the log of the sequence's length in chunks more of them.
size_t StreamScheduler::ChunkLimit() const {
  if (!growChunks)
    return chunkWindows;
  size_t share = (seqWindows + workers - 1) / workers;
  return std::min(chunkWindows,
                  std::max((size_t)STREAM_MIN_CHUNK_WINDOWS, share));
}

StreamScheduler::Chunk *StreamScheduler::NewChunk(const SequenceWindow *first,
                                                  bool newSequence) {
  chunks.emplace_back(new Chunk());
  Chunk *c = chunks.back().get();
  c->index = firstChunk + chunks.size() - 1;
  if (newSequence)
    seqWindows = 0;
  c->limit = ChunkLimit();
  c->seqID = first->seqID;
  c->name = first->sequenceName;
  c->start = first->start;
  // No stream comes before the first chunk of a sequence.
  c->startResolved = newSequence;
  c->startFinal = newSequence;
  c->settled.store(newSequence, std::memory_order_release);
  unwritten.push_back(c);
  DismissHelpers();
  return c;
}

// Reads windows into chunks; true when it did anything.
bool StreamScheduler::ReadWindows(std::unique_lock<std::mutex> &lk) {
  if (readingDone)
    return false;
  if (ultra->OutputFailed()) {
    // Nothing more will be written: end the input here, so that the streams
    // finish what they have and Run returns (AnalyzeFile then throws).
    readingDone = true;
    if (open != nullptr) {
      open->complete = true;
      open->lastInSeq = true;
    }
    changed.notify_all();
    return true;
  }
  // Measured from the chunks streams are reading, not from the first chunk
  // not yet written: a stream that takes chunks over leaves its own chunk
  // unwritten behind it.
  size_t first = NOT_READING;
  for (size_t r : reading)
    if (r != NOT_READING && r < first)
      first = r;
  if (first == NOT_READING)
    first = unwritten.empty() ? firstChunk + chunks.size()
                              : unwritten.front()->index;
  size_t openIndex = open == nullptr ? 0 : open->index;
  bool filled = false;
  if (reader->ReadyWindowsSize() == 0 && !reader->DoneReadingFile() &&
      reader->WaitingWindowsSize() > 0 && openIndex <= first + horizon) {
    // Only this thread uses the reader, and the windows it fills are none
    // of a chunk's: the streams need not wait for the file meanwhile.
    lk.unlock();
    reader->FillWindows(workers);
    lk.lock();
    filled = true;
  }

  // With the lock let go, what was notified meanwhile is looked at again
  // (see Run).
  bool progress = filled;
  SequenceWindow *w;
  while ((w = reader->GetReadyWindow()) != nullptr) {
    progress = true;
    bool newSeq = open == nullptr || open->seqID != w->seqID;
    if (newSeq || open->windows.size() >= open->limit) {
      if (open != nullptr) {
        open->complete = true;
        open->lastInSeq = newSeq;
        seqWindows += open->windows.size();
      }
      Chunk *c = NewChunk(w, newSeq);
      if (open != nullptr && !newSeq)
        open->next = c;
      open = c;
    }
    open->windows.push_back(w);
    open->inUse.push_back(0);
  }
  if (reader->DoneReadingFile() && reader->ReadyWindowsSize() == 0) {
    readingDone = true;
    if (open != nullptr) {
      open->complete = true;
      open->lastInSeq = true;
    }
    progress = true;
  }
  if (progress)
    changed.notify_all();
  return progress;
}

// Writes out the finished chunks in order; true when it wrote any. An
// absorbed chunk was analysed by the stream of an earlier chunk, which is
// written out by then (with its repeats).
bool StreamScheduler::WriteChunks(std::unique_lock<std::mutex> &lk) {
  bool progress = false;
  while (!unwritten.empty()) {
    Chunk *c = unwritten.front();
    if (!c->startFinal || (c->state != ChunkState::Absorbed && !c->finished))
      break;
    unwritten.pop_front();
    std::vector<RepeatRegion *> keep;
    keep.swap(c->repeats);
    if (!keep.empty()) {
      lk.unlock();
      ultra->DeliverRepeats(keep);
      lk.lock();
    }
    progress = true;
  }
  return progress;
}

// Frees the written chunks, in order, that nothing refers to any more: no
// stream runs on it or reads it or a chunk before it (whose next it is), and
// no chunk still to be written depends on it (ChunkRun::Finish reads its
// tail). Kept until the end, they would take memory in proportion to the
// number of sequences.
void StreamScheduler::FreeChunks() {
  while (!chunks.empty()) {
    Chunk *c = chunks.front().get();
    if (!unwritten.empty() && unwritten.front()->index <= c->index)
      return;
    if (c->stream != nullptr)
      return;
    for (size_t r : reading)
      if (r != NOT_READING && r <= c->index)
        return;
    for (Chunk *d : unwritten)
      if (d->dependsOn == c)
        return;
    for (auto r : c->repeats)
      delete r;
    chunks.pop_front();
    ++firstChunk;
  }
}

// Gives back the windows of c nobody will read again.
void StreamScheduler::TryRelease(Chunk *c) {
  if (!c->startFinal)
    return;
  bool any = false;
  while (c->releasedCount < c->ownerFed && c->inUse[c->releasedCount] == 0) {
    released.push_back(c->windows[c->releasedCount++]);
    any = true;
  }
  if (any)
    changed.notify_all();
}

// c's start is final: give its windows back, and make final the starts that
// depend on it.
void StreamScheduler::MakeFinal(Chunk *c) {
  if (c->startFinal)
    return;
  c->startFinal = true;
  c->settled.store(true, std::memory_order_release);
  TryRelease(c);
  for (auto d : c->dependents)
    if (d->startResolved && d->dependsOn == c)
      MakeFinal(d);
  changed.notify_all();
}

// The stream of chunk by resolved c's start.
void StreamScheduler::Resolve(Chunk *c, Chunk *by) {
  c->startResolved = true;
  c->dependsOn = by;
  by->dependents.push_back(c);
  if (by->startFinal)
    MakeFinal(c);
  changed.notify_all();
}

// The stream of b was overtaken: what it resolved is undone, and the stream
// that overtook it does it again.
void StreamScheduler::Revoke(Chunk *b) {
  for (auto d : b->dependents) {
    if (d->dependsOn != b)
      continue;
    d->startResolved = false;
    d->hasStitch = false;
    d->dependsOn = nullptr;
    if (d->state == ChunkState::Absorbed)
      d->ownerFed = 0;
  }
  b->dependents.clear();
}

// A worker runs streams on Waiting chunks; with none, it helps a running
// stream (see TeamToHelp) compute its columns, until a chunk is waiting
// again (NewChunk dismisses helpers).
void StreamScheduler::Worker(size_t me) {
  UModel *model = ultra->threads[me]->model;
  ColumnTeam team;
  model->team = &team;
  model->PlanTeam();
  SequenceStream stream(ultra, ultra->threads[me]);
  stream.KeepSettled();
  std::unique_lock<std::mutex> lk(lock);
  while (true) {
    Chunk *job = nullptr;
    size_t help = workers;
    TimedWait(changed, lk, stats.waitJob, [&]() {
      if (quit)
        return true;
      for (auto c : unwritten)
        if (c->state == ChunkState::Waiting && !c->windows.empty()) {
          job = c;
          return true;
        }
      help = TeamToHelp();
      return help != workers;
    });
    if (job != nullptr) {
      job->state = ChunkState::Running;
      teams[me] = &team;
      team.Open();
      ChunkRun(this, job, stream, me, lk).Run();
      team.Close(); // its helpers have left
      teams[me] = nullptr;
      continue;
    }
    if (help == workers)
      break; // quit
    HelpTeam(help, lk, nullptr);
  }
  // A thread that chose this team (HelpTeam) may not have reached it yet.
  changed.wait(lk, [&]() { return helping[me] == 0; });
  model->team = nullptr;
  stats += stream.Stats();
}

// The running stream to help, if any is worth helping (its model splits
// columns): the one with the fewest helpers, then the earliest in the
// input. Every running stream holds up the chunks after it (their starts
// become final only once it stitches), so the help is shared.
size_t StreamScheduler::TeamToHelp() const {
  size_t best = workers;
  for (size_t w = 0; w < workers; ++w) {
    if (teams[w] == nullptr || !teams[w]->IsOpen() ||
        !ultra->threads[w]->model->SplitsColumns() ||
        reading[w] == NOT_READING)
      continue;
    if (best == workers || helping[w] < helping[best] ||
        (helping[w] == helping[best] && reading[w] < reading[best]))
      best = w;
  }
  return best;
}

// Helps worker w's stream until stop is set (or the team is closed or
// dismissed); called and returns under the lock.
void StreamScheduler::HelpTeam(size_t w, std::unique_lock<std::mutex> &lk,
                               const std::atomic<bool> *stop) {
  ColumnTeam *team = teams[w];
  // Read under the lock, as DismissHelpers runs: a chunk that is waiting
  // from now on sends this thread back.
  const unsigned long long dismissal = team->Dismissals();
  ++helping[w];
  lk.unlock();
  auto t0 = std::chrono::steady_clock::now();
  team->Help(dismissal, stop);
  double t = Seconds(t0);
  lk.lock();
  --helping[w];
  stats.helping += t;
  if (helping[w] == 0)
    changed.notify_all(); // see Worker
}

// A chunk is waiting: helpers go back to running streams.
void StreamScheduler::DismissHelpers() {
  for (auto t : teams)
    if (t != nullptr)
      t->Dismiss();
}

void StreamScheduler::Run() {
  std::vector<std::thread> pool;
  for (size_t t = 0; t < workers; ++t)
    pool.emplace_back([this, t]() { Worker(t); });

  // This thread reads windows into chunks, gives released windows back to
  // the reader and writes the chunks out in order.
  std::unique_lock<std::mutex> lk(lock);
  while (true) {
    for (auto w : released)
      reader->AddWaitingWindow(w);
    bool progress = !released.empty();
    released.clear();
    progress |= ReadWindows(lk);
    progress |= WriteChunks(lk);
    FreeChunks();
    if (readingDone && unwritten.empty())
      break;
    // Everything this waits for (windows released, chunks finished or
    // final) notifies under the lock, which this thread holds from its
    // checks to here.
    if (!progress)
      changed.wait(lk);
  }
  quit = true;
  changed.notify_all();
  lk.unlock();
  for (auto &t : pool)
    t.join();
  for (auto &c : chunks)
    for (auto r : c->repeats)
      delete r;
}
