//
//  SequenceWindow.cpp
//  ultraP
//

#include "SequenceWindow.hpp"
#include <random>

void SequenceWindow::PrepareWindow(std::string seqName, unsigned long sid,
                                   unsigned long strt) {
  sequenceName = seqName;

  start = strt;
  seqID = sid;

  length = 0;
}

long long SequenceWindow::ReadLine(std::string line, long long place,
                                   unsigned long long &total_seq_length) {
  unsigned long windowRemaining = maxLength - length;
  unsigned long charactersToRead = windowRemaining;

  if (charactersToRead > line.length() - place) {
    charactersToRead = line.length() - place;
  }

  if (line[0] == ';')
    return READ_ALL;

  else if (line[0] == '>')
    return -1;

  for (int i = 0; i < charactersToRead; ++i) {
    char c = line[place++];
    if (isalnum(c)) {
      symbol s = SymbolForChar(c);
      seq[length++] = s;
      total_seq_length += 1;
    }
  }

  if (place >= line.length())
    return READ_ALL;

  return place;
}

SequenceWindow::SequenceWindow(unsigned long ml) {

  maxLength = ml;

  sequenceName.reserve(4096);
  sequenceName = "";

  seq = (symbol *)malloc(sizeof(symbol) * (maxLength + 1));

  length = 0;
  start = 0;

  seqID = -1;
  readID = -1;
}

SequenceWindow::~SequenceWindow() {
  free(seq);
}

bool CompareSequenceWindows::operator()(SequenceWindow *lhs,
                                        SequenceWindow *rhs) {
  return lhs->readID > rhs->readID;
}

void ShuffleSequenceWindow(SequenceWindow *window) {
  std::random_device rd; // a seed source for the random number engine
  std::mt19937 gen(rd());
  std::uniform_int_distribution<unsigned long long> dist;
  for (unsigned long long i = 0; i < window->length; ++i) {
    unsigned long long j = dist(gen);
    j = (j % (window->length - i)) + i;
    std::swap(window->seq[i], window->seq[j]);
  }
}