//
//  FASTAReader.cpp
//  ultraP
//

#include "FASTAReader.hpp"

bool FASTAReader::ReadSpecialLine() {
  if (line[0] == '>') {
    sequenceName = line.substr(1, std::string::npos);
    sequenceID++;
    symbolsReadInSeq = 0;
    linePlace = READ_ALL;
    return true;
  }

  return false;
}

bool FASTAReader::FillWindows(size_t limit) {
  if (doneReadingFile) {
    if (file.is_open())
      file.close();
    return true;
  }

  size_t filled = 0;
  // Stopping early loses nothing: the window that reaches the end of the
  // file takes the rest of it, so nothing stays buffered.
  while (filled < limit && !waitingWindows.empty() &&
         (!doneReadingFile || linePlace != READ_ALL)) {

    SequenceWindow *win = GetWaitingWindow();
    if (ReadWindow(win) == false) {
      return false;
    }

    if (win->length > 0) {
      AddReadyWindow(win);
      ++filled;
    } else
      AddWaitingWindow(win);
  }

  return true;
}

bool FASTAReader::ReadWindow(SequenceWindow *window) {

  bool resetSymbolCount = false;

  window->PrepareWindow(sequenceName, sequenceID, symbolsReadInSeq);

  while (true) {
    if (linePlace >= 0 && linePlace < READ_ALL) {
      linePlace = window->ReadLine(line, linePlace, total_seq_length);

      // Check to see if we can't read anything else into the window
      if (linePlace >= 0 && linePlace < READ_ALL) {
        break;
      }
    }

    if (linePlace == -1) {
      ReadSpecialLine();

      // We're done
      if (window->length > 0) {
        resetSymbolCount = true;
        break;
      }

      // We're just beginning
      else {
        symbolsReadInSeq = 0;
        window->PrepareWindow(sequenceName, sequenceID, symbolsReadInSeq);
      }
    }

    if (linePlace >= READ_ALL) {
      if (std::getline(file, line, '\n')) {
        linePlace = 0;
      }

      else {
        doneReadingFile = true;
        file.close();
        break;
      }
    }
  }

  symbolsReadInSeq += window->length;

  if (resetSymbolCount)
    symbolsReadInSeq = 0;

  if (shuffle) {
    ShuffleSequenceWindow(window);
  }

  window->readID = readID++;

  return true;
}

SequenceWindow *FASTAReader::GetReadyWindow() {

  SequenceWindow *retval = NULL;
  if (multithread)
    pthread_mutex_lock(&readyLock);

  if (readyWindows.size() > 0) {

    retval = readyWindows.front();
    std::pop_heap(readyWindows.begin(), readyWindows.end(),
                  CompareSequenceWindows());
    readyWindows.pop_back();
  }

  if (multithread)
    pthread_mutex_unlock(&readyLock);
  return retval;
}

SequenceWindow *FASTAReader::GetWaitingWindow() {
  SequenceWindow *retval = NULL;
  if (multithread)
    pthread_mutex_lock(&waitingLock);

  if (waitingWindows.size() > 0) {

    retval = waitingWindows.back();
    waitingWindows.pop_back();
  }

  if (multithread)
    pthread_mutex_unlock(&waitingLock);
  return retval;
}

bool FASTAReader::AddReadyWindow(SequenceWindow *window) {
  if (multithread)
    pthread_mutex_lock(&readyLock);
  readyWindows.push_back(window);
  std::push_heap(readyWindows.begin(), readyWindows.end(),
                 CompareSequenceWindows());

  if (multithread)
    pthread_mutex_unlock(&readyLock);
  return true;
}

bool FASTAReader::AddWaitingWindow(SequenceWindow *window) {
  if (multithread)
    pthread_mutex_lock(&waitingLock);

  waitingWindows.push_back(window);

  if (multithread)
    pthread_mutex_unlock(&waitingLock);

  return true;
}

FASTAReader::FASTAReader(std::string filePath, int mxWindows,
                         unsigned long mxSeqLength) {

  total_seq_length = 0;

  sequenceName = "";
  sequenceID = 0;
  readID = 0;
  symbolsReadInSeq = 0;

  isReading = false;

  if (pthread_mutex_init(&waitingLock, NULL) != 0) {
    fprintf(stderr, "Failed to create waiting mutex. Exiting.\n");
    exit(1);
  }

  if (pthread_mutex_init(&readyLock, NULL) != 0) {
    fprintf(stderr, "Failed to create ready mutex. Exiting.\n");
    exit(1);
  }

  windows.reserve(mxWindows + 1);
  waitingWindows.reserve(mxWindows + 1);
  readyWindows.reserve(mxWindows + 1);

  doneReadingFile = false;

  maxWindows = mxWindows;
  maxSeqLength = mxSeqLength;

  for (int i = 0; i < maxWindows; ++i) {
    SequenceWindow *newWindow = new SequenceWindow(maxSeqLength);
    AddWaitingWindow(newWindow);
    windows.push_back(newWindow);
  }

  file.open(filePath, std::ios::in);
  if (!file.is_open()) {
    fprintf(stderr, "Unable to open file: %s\n", filePath.c_str());
    exit(1);
  }

  line.reserve(4086);
  line = "";
  linePlace = 0;
}

FASTAReader::~FASTAReader() {
  if (file.is_open())
    file.close();

  for (int i = 0; i < maxWindows; ++i) {
    delete windows[i];
  }
  windows.clear();
  readyWindows.clear();
  waitingWindows.clear();
}
