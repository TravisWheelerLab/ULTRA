//
//  StreamScheduler.hpp
//  ultraP
//
//  The analysis with several threads.
//
//  A sequence is cut into chunks of whole read windows, each analysed by
//  its own SequenceStream from a cold start. A stream that reaches the end
//  of its chunk goes on into the next one, alongside that chunk's own
//  stream (SequenceStream::BeginWalk: a cheaper kernel that computes the
//  same pointers), until it can stitch to it at a cell the path of one
//  stream over the whole sequence must go through: one that both streams
//  settle, every path of each going through it with everything its scores
//  come from (SequenceStream::SettledCell). The stream ends at that cell
//  (SequenceStream::StitchAt) and the next chunk's stream has the rest.
//
//  A chunk's stream extracts its repeats as if its start were known
//  (SequenceStream::BeginProvisional) and corrects them once it is
//  (SequenceStream::Settle): the columns up to the stitch are the stream
//  before's, and a repeat open at the stitch is joined with the stream
//  before's part of it (SequenceStream::Ends).
//
//  If the two are never stitched (the stream catches up with the next
//  chunk's), the stream takes the next chunk over; a chunk nobody has
//  started is taken as it is. A stream does all this before its own start
//  is final, so what it resolved depends on its own chunk: a chunk is final
//  (its windows are given back and its repeats written) only once every
//  start it depends on is, and when a stream is overtaken what it resolved
//  is undone (Revoke) and done again by the stream that overtook it.
//
//  One thread reads the windows into chunks, gives finished windows back to
//  the reader and writes the chunks out in order; the others run streams.
//

#ifndef StreamScheduler_hpp
#define StreamScheduler_hpp

#include <atomic>
#include <condition_variable>
#include <deque>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

#include "ColumnTeam.hpp"
#include "SequenceStream.hpp"
#include "SequenceWindow.hpp"

class Ultra;
struct Settings;
class FileReader;

class StreamScheduler {
public:
  explicit StreamScheduler(Ultra *ultra);
  // Analyses the input, handing the repeats to Ultra in order.
  void Run();
  const StreamStats &Stats() const { return stats; }

private:
  // Chunk::state: Waiting for a stream; Running its own stream; or Absorbed
  // by the stream of an earlier chunk.
  enum class ChunkState { Waiting, Running, Absorbed };

  struct Chunk {
    size_t index = 0;
    size_t limit = 0; // windows it takes at most
    unsigned long seqID = 0;
    std::string name;
    unsigned long start = 0;
    std::vector<SequenceWindow *> windows;
    std::vector<int> inUse; // streams feeding each window right now
    bool complete = false;  // no more windows will be added
    bool lastInSeq = false; // valid once complete
    Chunk *next = nullptr;  // in the same sequence

    ChunkState state = ChunkState::Waiting;
    bool cancelled = false;           // its own stream was overtaken
    SequenceStream *stream = nullptr; // its own, while it runs
    // Its stream is looking (without the lock) at the next chunk's stream
    bool looking = false;

    // The stream before stitched to this one (or took it over, or there is
    // none).
    bool startResolved = false;
    // That stream's own chunk, whose start must be final for this one's to
    // be.
    Chunk *dependsOn = nullptr;
    std::vector<Chunk *> dependents;
    // The start is resolved and so is every start it depends on.
    bool startFinal = false;
    // startFinal or cancelled (read without the lock by a stream that helps
    // others while it waits for that, see ChunkRun::Finish)
    std::atomic<bool> settled{false};
    // The stitch: columns up to it are the stream before's; its row there,
    // and how much higher this stream's scores are (later = earlier +
    // delta at the stitch cell)
    bool hasStitch = false;
    unsigned long stitch = 0;
    int stitchRow = 0;
    double delta = 0;
    size_t ownerFed = 0;      // windows fed by the stream that owns them
    size_t releasedCount = 0; // windows given back, always the first ones

    bool finished = false;
    std::vector<RepeatRegion *> repeats;
    // A repeat still open where this chunk's stream ended (tailOpen), for
    // the next chunk to join; valid once tailReady.
    bool tailReady = false;
    bool tailOpen = false;
    SequenceStream::Path tail;
  };

  // One stream analysing a chunk (and what it goes on into).
  class ChunkRun;

  Ultra *ultra;
  Settings *settings;
  FileReader *reader;
  StreamStats stats;

  size_t workers = 1;
  size_t horizon = 0;      // chunks read ahead (see ReadWindows)
  size_t chunkWindows = 0; // windows of a chunk (at most, see ChunkLimit)
  // Without a plan (the input's length unknown, as on a pipe), chunks grow
  // along each sequence from the smallest (see ChunkLimit).
  bool growChunks = false;
  size_t seqWindows = 0; // windows of the open sequence in earlier chunks
  unsigned long coldStart = 0; // StreamColdStart: no stitch before it
  unsigned long minCheckStep = 0; // the columns a stream keeps (shortest
                                  // step between looks for a stitch)

  std::mutex lock;
  std::condition_variable changed;
  std::deque<Chunk *> unwritten;              // in order
  // Chunks not yet freed (see FreeChunks), in order; the first has index
  // firstChunk.
  std::deque<std::unique_ptr<Chunk>> chunks;
  size_t firstChunk = 0;
  std::vector<SequenceWindow *> released;     // for the reader
  std::vector<size_t> reading;                // chunk each stream reads
  std::vector<ColumnTeam *> teams;            // of each running stream
  std::vector<int> helping;                   // threads helping each
  bool readingDone = false;
  bool quit = false;
  Chunk *open = nullptr; // being read into

  static const size_t NOT_READING = (size_t)-1;

  void Plan();
  void Worker(size_t me);
  // All under lock:
  bool ReadWindows(std::unique_lock<std::mutex> &lk);
  bool WriteChunks(std::unique_lock<std::mutex> &lk);
  void FreeChunks();
  Chunk *NewChunk(const SequenceWindow *first, bool newSequence);
  size_t ChunkLimit() const;
  size_t TeamToHelp() const; // a worker, or workers for none
  void HelpTeam(size_t w, std::unique_lock<std::mutex> &lk,
                const std::atomic<bool> *stop);
  void DismissHelpers();
  void TryRelease(Chunk *c);
  void MakeFinal(Chunk *c);
  void Resolve(Chunk *c, Chunk *by);
  void Revoke(Chunk *b);
};

#endif /* StreamScheduler_hpp */
