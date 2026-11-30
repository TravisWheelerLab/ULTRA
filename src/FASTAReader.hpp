//
//  FASTAReader.hpp
//  ultraP
//

#ifndef FASTAReader_hpp
#define FASTAReader_hpp

#include <stdio.h>

#include <deque>
#include <fstream>
#include <iostream>
#include <pthread.h>
#include <queue>
#include <sstream>
#include <stack>
#include <string>

#include "SequenceWindow.hpp"

class FASTAReader {
public:
  std::ifstream file;

  std::string line;
  long long linePlace = 0;
  unsigned long long total_seq_length = 0;

  // TODO: change to queues
  std::vector<SequenceWindow *> windows;
  std::vector<SequenceWindow *> readyWindows;
  std::vector<SequenceWindow *> waitingWindows;

  bool shuffle = false;
  int maxWindows;
  unsigned long maxSeqLength;

  std::string sequenceName = "";
  unsigned long sequenceID = 0;
  unsigned long readID = 0; // read id's may not be contiguous
  unsigned long symbolsReadInSeq = 0;

  bool doneReadingFile;
  bool isReading;

  // Reads windows in file order into the free windows of the pool. With a
  // pool, stops once limit windows have been made ready; windows are read in
  // file order whatever the limit, so their contents and read ids do not
  // depend on it.
  bool FillWindows(size_t limit = (size_t)-1);
  bool ReadWindow(SequenceWindow *window);

  bool multithread = true;
  pthread_mutex_t readyLock;
  pthread_mutex_t waitingLock;

  bool ReadSpecialLine(); // Returns true if it is a new sequence

  SequenceWindow *GetReadyWindow();
  bool AddReadyWindow(SequenceWindow *window);

  SequenceWindow *GetWaitingWindow();
  bool AddWaitingWindow(SequenceWindow *window);

  FASTAReader(std::string filePath, int maxWindows = 100,
              unsigned long maxSeqLength = 10000);
  ~FASTAReader();
};

#endif /* FASTAReader_hpp */
