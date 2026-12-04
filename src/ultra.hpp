//
//  ultra.hpp
//  ultraP
//

#ifndef ultra_hpp
#define ultra_hpp

#include <algorithm>
#include <pthread.h>
#include <stdio.h>
#include <unordered_map>
#include <vector>

#include "BEDFileWriter.hpp"
#include "FASTAReader.hpp"
#include "FileReader.hpp"
#include "JSONFileWriter.hpp"
#include "RepeatFileWriter.hpp"
#include "RepeatSplitter.hpp"
#include "SequenceStream.hpp"
#include "TabFileWriter.hpp"
#include "cli.hpp"
#include "mask.hpp"
#include "repeat.hpp"
#include "umatrix.hpp"
#include "umodel.hpp"

class Ultra;

// The model and splitter one worker thread analyses sequences with.
typedef struct s_uthread {
  int id;
  Ultra *ultra;
  UModel *model;
  SplitWindow *splitter;
} uthread;

class Ultra {
public:
  Settings *settings = NULL;

  FileReader *reader = NULL;
  std::vector<RepeatFileWriter *> writers;
  std::vector<FILE *> outs;

  int numberOfThreads = 1;

  FILE *settings_out;

  float scoreThreshold = 0.0;

  bool shuffleSequence = false;

  unsigned long repeatBuffer = 2000;

  unsigned long long total_coverage = 0;
  unsigned long long last_seq_id = 0;
  unsigned long long last_rep_end = 0;

  std::unordered_map<unsigned long long, std::vector<mregion> *> masks_for_seq{};
  std::vector<RepeatRegion *> outRepeats{};
  std::vector<UModel *> models{};

  std::vector<uthread *> threads{};

  void StoreMaskForRegion(RepeatRegion *r);

  void AnalyzeFile();
  void ProcessRepeat(RepeatRegion *r, SequenceWindow *sequence, UMatrix *matrix,
                     uthread *thrd);

  // One SequenceStream, or StreamScheduler with threads
  void AnalyzeFileStreaming();
  // Hands repeats, complete and in sequence order, to the output queue.
  void DeliverRepeats(std::vector<RepeatRegion *> &repeats);
  // OutputRepeats keeps the repeats of the last JOIN_READS batches, which
  // may still be joined with the next ones.
  static const unsigned long long JOIN_READS = 3;
  StreamStats streamStats;

  // Read id of the last batch delivered
  unsigned long long activeReadID = 0;

  // Writing the output failed (with this reason): nothing more is written
  // or analysed, and AnalyzeFile throws an UltraError once the threads are
  // done (StreamScheduler stops reading when it sees this).
  std::string outputError;
  bool OutputFailed() const { return !outputError.empty(); }
  void OutputRepeats(bool flush = false);
  void OutputRepeat(RepeatRegion *r, bool isSubRep = false);

  std::vector<RepeatRegion *> *FindRepeatsInString(const std::string &s);

  void OutputULTRASettings();
  void InitializeWriter();

  double PvalForScore(float score) const;

  SequenceWindow *GetSequenceWindow(SequenceWindow *seq);

  void SortRepeatRegions();
  unsigned long long Coverage();

  Ultra(Settings *settings);
  ~Ultra();
};

class CompareRepeatOrder {
public:
  bool operator()(RepeatRegion *lhs, RepeatRegion *rhs);
};

#endif /* ultra_hpp */
