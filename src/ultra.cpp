//
//  ultra.cpp
//  ultraP
//

#include "UltraError.hpp"
#include <cerrno>
#include <climits>
#include <cmath>
#include <cstring>

#include "StreamScheduler.hpp"
#include "ultra.hpp"
const unsigned long long Ultra::JOIN_READS;

void Ultra::AnalyzeFile() {

  if (numberOfThreads <= 0)
    ThrowError("Number of threads must be greater than 0.");
  reader->fastaReader->shuffle = shuffleSequence;
  OutputULTRASettings();
  InitializeWriter();
  AnalyzeFileStreaming();
  if (OutputFailed())
    ThrowError("Error writing output: %s", outputError.c_str());
}

void Ultra::InitializeWriter() {
  for (int i = 0; i < writers.size(); ++i) {
    writers[i]->InitializeWriter(this, outs[i]);
  }
}

// Returns seq to the pool of free windows, refills the pool when no ready
// window is left, and takes the ready window with the smallest read ID.
SequenceWindow *Ultra::GetSequenceWindow(SequenceWindow *seq) {
  if (seq != nullptr)
    reader->AddWaitingWindow(seq);

  if (!reader->DoneReadingFile() && !reader->IsReading() &&
      reader->ReadyWindowsSize() == 0) {
    reader->SetIsReading(true);
    reader->FillWindows();
    reader->SetIsReading(false);
  }

  return reader->GetReadyWindow();
}

double Ultra::PvalForScore(float score) const {
  double loc = settings->p_value_loc;
  double scale = settings->p_value_scale;
  double freq = settings->p_value_freq;
  return exp(-1.0 * (score - loc) / scale) * freq;
}

// Library entry point: analyses seq as one sequence and returns its
// repeats (coordinates from 0), which are not filtered, joined or written.
std::vector<RepeatRegion *> *
Ultra::FindRepeatsInString(const std::string &seq) {
  std::vector<symbol> symbols(seq.length());
  for (size_t i = 0; i < seq.length(); ++i)
    symbols[i] = SymbolForChar(seq[i]);
  SequenceStream stream(this, threads[0]);
  stream.Begin("", 0, 0);
  stream.Feed(symbols.data(), (unsigned long)symbols.size());
  stream.End();
  std::vector<RepeatRegion *> *repeats = new std::vector<RepeatRegion *>();
  stream.TakeRepeats(*repeats);
  return repeats;
}

void Ultra::ProcessRepeat(RepeatRegion *r, SequenceWindow *sequence,
                          UMatrix *matrix, uthread *uth) {
  r->StoreSequence(sequence);
  r->StoreTraceback(matrix);
  r->StoreScores(matrix);
  r->GetLogoNumbers();
  int splitWindow = std::max(r->repeatPeriod * settings->split_depth,
                             settings->min_split_window);
  if (r->repeatPeriod <= settings->max_split) {
    if (r->repeatLength > 2 * splitWindow) {
      r->splits = uth->splitter->SplitsForRegion(r, splitWindow,
                                                 settings->split_threshold);
      r->consensi = uth->splitter->ConsensiForSplit(r, r->splits, 0.65);
      ValidateSplits(r->consensi, r->splits, 0.85);
    } else {
      r->splits = new std::vector<int>;
      r->consensi = new std::vector<std::string>;
      r->consensi->push_back(r->string_consensus);
    }
  }
}

// Hands repeats, complete and in sequence order, to the output queue,
// writing out what is complete once the queue is over repeatBuffer. Each
// batch gets its own read id, so that OutputRepeats can still join a repeat
// with the next batch's (the first period of a repeat can reach back over
// the end of the one before).
void Ultra::DeliverRepeats(std::vector<RepeatRegion *> &repeats) {
  if (repeats.empty())
    return;
  if (OutputFailed()) {
    for (auto r : repeats)
      delete r;
    repeats.clear();
    return;
  }
  ++activeReadID;
  for (auto r : repeats)
    r->readID = activeReadID;
  outRepeats.insert(outRepeats.end(), repeats.begin(), repeats.end());
  repeats.clear();
  if (outRepeats.size() > repeatBuffer &&
      !this->settings->disable_streaming_out)
    OutputRepeats();
}

// One thread: a single SequenceStream fed every reader window in file
// order. Several: StreamScheduler.
void Ultra::AnalyzeFileStreaming() {
  if (numberOfThreads > 1) {
    StreamScheduler scheduler(this);
    scheduler.Run();
    streamStats += scheduler.Stats();
  } else {
    SequenceStream stream(this, threads[0]);
    bool active = false;
    unsigned long seqID = 0;
    std::vector<RepeatRegion *> repeats;
    SequenceWindow *w = GetSequenceWindow(nullptr);
    while ((w != nullptr || !reader->DoneReadingFile()) && !OutputFailed()) {
      if (w != nullptr) {
        if (!active || w->seqID != seqID) {
          if (active)
            stream.End();
          stream.Begin(w->sequenceName, w->seqID, w->start);
          seqID = w->seqID;
          active = true;
        }
        stream.Feed(w->seq, w->length);
        stream.TakeRepeats(repeats);
        DeliverRepeats(repeats);
      }
      w = GetSequenceWindow(w);
    }
    if (active)
      stream.End();
    stream.TakeRepeats(repeats);
    DeliverRepeats(repeats);
    streamStats += stream.Stats();
  }
  if (streamStats.unresolved > 0)
    fprintf(stderr,
            "Warning: %llu kept paths of long repeats could not be matched; "
            "please report this at "
            "https://github.com/TravisWheelerLab/ULTRA/issues\n",
            streamStats.unresolved);
  if (settings->stream_stats)
    streamStats.Print(stderr, numberOfThreads > 1);
}

// Sorts outRepeats, then joins and writes every repeat from batches more
// than JOIN_READS back (all of them when flush, which also ends the
// writers).
void Ultra::OutputRepeats(bool flush) {
  if (OutputFailed()) {
    // Nothing more is written; at the end the error is thrown (with threads
    // running, it is noted and the analysis winds down, see OutputFailed).
    for (auto r : outRepeats)
      delete r;
    outRepeats.clear();
    if (flush)
      ThrowError("Error writing output: %s", outputError.c_str());
    return;
  }

  if (!flush && settings->disable_streaming_out)
    return;
  // Repeats from batches at least this far on may still be joined with the
  // next batches' repeats, so they wait.
  unsigned long long maxReadID = activeReadID;
  maxReadID = maxReadID > JOIN_READS ? maxReadID - JOIN_READS : 0;

  if (flush) {
    // Everything is written.
    maxReadID = ULLONG_MAX;
  }

  SortRepeatRegions();

  while (!outRepeats.empty()) {

    RepeatRegion *r = outRepeats.back();

    if (r->readID >= maxReadID) {
      break;
    }

    outRepeats.pop_back();

    // Join r with its continuations
    while (!outRepeats.empty()) {
      if (outRepeats.back()->readID >= maxReadID) {
        outRepeats.push_back(r);
        return;
      }

      // The repeat to join r with: the next one if it overlaps r with the
      // same period. Otherwise the first later one that still starts within
      // r and has r's period: a repeat of another period found inside r,
      // such as a microsatellite in a satellite's unit, can sort between r
      // and its continuation from the next batch.
      long take = -1;
      if (repeats_overlap(r, outRepeats.back())) {
        take = (long)outRepeats.size() - 1;
      } else {
        unsigned long rEnd = r->sequenceStart + r->repeatLength;
        for (long k = (long)outRepeats.size() - 2; k >= 0; --k) {
          RepeatRegion *c = outRepeats[k];
          if (c->sequenceID != r->sequenceID || c->sequenceStart > rEnd)
            break;
          if (c->readID >= maxReadID) {
            // Not final yet: wait, as for the next repeat.
            outRepeats.push_back(r);
            return;
          }
          if (repeats_overlap(r, c)) {
            take = k;
            break;
          }
        }
      }
      if (take < 0)
        break;

      auto old_r = r;
      r = joint_repeat_region(r, outRepeats[take]);
      if (r->splits != nullptr)
        ValidateSplits(r->consensi, r->splits, 0.85);

      delete old_r;
      delete outRepeats[take];
      outRepeats.erase(outRepeats.begin() + take);
    }

    r->SortConsensi();
    if (r->regionScore >= scoreThreshold &&
        r->repeatLength >= settings->min_length &&
        r->repeatLength / r->repeatPeriod >= settings->min_units)
      OutputRepeat(r);

    delete r;
    r = nullptr;
  }

  if (flush) {
    for (auto writer : writers)
      writer->EndWriter();
  }

  // A write error (a full disk, say) ends the run (a closed pipe ends it
  // with SIGPIPE before this): noted here, where threads may be running, and
  // thrown once they are done.
  for (auto out : outs) {
    if (fflush(out) != 0 || ferror(out)) {
      outputError = strerror(errno);
      if (flush)
        ThrowError("Error writing output: %s", outputError.c_str());
      return;
    }
  }
}

void Ultra::OutputULTRASettings() {
  if (!settings->hide_settings) {
    fprintf(settings_out, "{\"Version\": \"%s\", \n", ULTRA_VERSION_STRING);
    fprintf(settings_out, "\"Parameters\": {\n");
    fprintf(settings_out, "%s}}\n", settings->json_string().c_str());
  }

  if (settings_out != stdout)
    fclose(settings_out);
}

void Ultra::OutputRepeat(RepeatRegion *r, bool isSubRep) {

  // Coverage is counted per sequence
  if (r->sequenceID != last_seq_id) {
    last_seq_id = r->sequenceID;
    last_rep_end = 0;
  }

  auto rep_start = r->sequenceStart;
  if (rep_start < last_rep_end) {
    rep_start = last_rep_end;
  }

  if (rep_start < r->sequenceStart + r->repeatLength) {
    total_coverage += (r->sequenceStart + r->repeatLength) - rep_start;
  }

  if (r->sequenceStart + r->repeatLength > last_rep_end) {
    last_rep_end = r->sequenceStart + r->repeatLength;
  }

  if (!settings->suppress_out)
    for (auto writer : writers)
      writer->WriteRepeat(r);

  if (settings->produce_mask) {
    this->StoreMaskForRegion(r);
  }
}

void Ultra::StoreMaskForRegion(RepeatRegion *r) {
  if (masks_for_seq.find(r->sequenceID) == masks_for_seq.end())
    masks_for_seq[r->sequenceID] = new std::vector<mregion>();
  masks_for_seq[r->sequenceID]->push_back(
      mregion{r->sequenceStart, r->repeatLength + r->sequenceStart});
}

void Ultra::SortRepeatRegions() {
  std::sort(outRepeats.begin(), outRepeats.end(), CompareRepeatOrder());
}

unsigned long long Ultra::Coverage() { return total_coverage; }

Ultra::Ultra(Settings *s) {
  settings = s;

  settings_out = stdout;

  if (!settings->out_file.empty()) {

    int c = 0;
    if (settings->ultra_out)
      c++;
    if (settings->json_out)
      c++;
    if (settings->bed_out)
      c++;
    if (c > 1) {
      if (settings->ultra_out) {
        std::string ultra_path = settings->out_file + ".tsv";
        FILE *out = fopen(ultra_path.c_str(), "w");
        if (out == NULL) {
          ThrowError("Unable to open output file %s", ultra_path.c_str());
        }
        outs.push_back(out);
        writers.push_back(new TabFileWriter());
      }

      if (settings->json_out) {
        std::string json_path = settings->out_file + ".json";
        FILE *out = fopen(json_path.c_str(), "w");
        if (out == NULL) {
          ThrowError("Unable to open output file %s", json_path.c_str());
        }
        outs.push_back(out);
        writers.push_back(new JSONFileWriter());
      }

      if (settings->bed_out) {
        std::string bed_path = settings->out_file + ".bed";
        FILE *out = fopen(bed_path.c_str(), "w");
        if (out == NULL) {
          ThrowError("Unable to open output file %s", bed_path.c_str());
        }
        outs.push_back(out);
        writers.push_back(new BEDFileWriter());
      }
    }

    else {
      FILE *out = fopen(settings->out_file.c_str(), "w");
      if (out == NULL) {
        ThrowError("Unable to open output file %s",
                   settings->out_file.c_str());
      }
      outs.push_back(out);
      if (settings->ultra_out)
        writers.push_back(new TabFileWriter());
      else if (settings->json_out)
        writers.push_back(new JSONFileWriter());
      else if (settings->bed_out)
        writers.push_back(new BEDFileWriter());
    }

    std::string settings_file_path = settings->out_file + ".settings";
    if (!settings->hide_settings) {
      settings_out = fopen(settings_file_path.c_str(), "w");
      if (settings_out == NULL) {
        ThrowError("Unable to open settings output file %s",
                   settings_file_path.c_str());
      }
    }

  } else {
    if (settings->ultra_out)
      writers.push_back(new TabFileWriter());
    else if (settings->json_out)
      writers.push_back(new JSONFileWriter());
    else if (settings->bed_out)
      writers.push_back(new BEDFileWriter());
    outs.push_back(stdout);
  }

  numberOfThreads = settings->threads;
  scoreThreshold = settings->min_score;
  if (!settings->run_without_reader) {
    const unsigned long readSize = settings->stream_read_window();
    const int readWindows =
        (int)std::min<long long>(settings->stream_pool_windows(), INT_MAX);
    reader = new FileReader(settings->in_file, readWindows, readSize, false);
    reader->fastaReader->shuffle = shuffleSequence;
  }

  // SequenceStream holds matrix_buffer symbols in a matrix of 3 more columns
  // (see its constructor)
  const int matrixLength = (int)(settings->matrix_buffer + 3);
  for (int i = 0; i < numberOfThreads; ++i) {
    // Orders are 1..maxPeriod - 1, so -p P needs maxPeriod = P + 1.
    UModel *mod = new UModel(settings->max_period + 1, settings->max_insert,
                             settings->max_delete, matrixLength);

    settings->configure_model(mod);
    if (i == 0)
      mod->CheckScoreRange((unsigned long long)matrixLength);

    models.push_back(mod);
  }

  for (int i = 0; i < numberOfThreads; ++i) {
    uthread *newThread = new uthread;
    newThread->id = i;
    newThread->ultra = this;
    newThread->model = models[i];
    newThread->splitter = new SplitWindow();
    if (!settings->no_split)
      newThread->splitter->AllocateSplitWindow(4, settings->max_period + 1);
    else
      newThread->splitter->maxPeriod = 0;
    threads.push_back(newThread);
  }

  // Only the main thread reads windows, so the reader needs no locks.
  if (!settings->run_without_reader) {
    reader->multithread = false;
    reader->fastaReader->multithread = false;
  }
}

Ultra::~Ultra() {
  settings = nullptr;

  delete reader;
  reader = nullptr;

  for (auto writer : writers) {
    delete writer;
  }
  writers.clear();

  for (auto out : outs) {
    if (out != stdout && out != nullptr) {
      fclose(out);
    }
  }
  outs.clear();

  for (auto &pair : masks_for_seq) {
    delete pair.second; // pair.second is a std::vector<mregion> *
  }
  masks_for_seq.clear();

  for (auto val : outRepeats) {
    delete val;
  }
  outRepeats.clear();

  for (auto val : models) {
    delete val;
  }
  models.clear();

  for (auto val : threads) {
    val->splitter->DeallocSplitWindow();
    delete val->splitter;
    delete val;
  }
  threads.clear();
}

bool CompareRepeatOrder::operator()(RepeatRegion *lhs, RepeatRegion *rhs) {
  if (lhs->sequenceID != rhs->sequenceID) {
    return lhs->sequenceID > rhs->sequenceID;
  }

  if (lhs->sequenceStart != rhs->sequenceStart)
    return lhs->sequenceStart > rhs->sequenceStart;
  // A total order, so that repeats with the same start are written in the
  // same order however the input was cut into batches (threads)
  if (lhs->repeatLength != rhs->repeatLength)
    return lhs->repeatLength > rhs->repeatLength;
  if (lhs->repeatPeriod != rhs->repeatPeriod)
    return lhs->repeatPeriod > rhs->repeatPeriod;
  return lhs->regionScore > rhs->regionScore;
}
