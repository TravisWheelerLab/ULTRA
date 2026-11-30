//
//  SequenceWindow.hpp
//  ultraP
//

#ifndef SequenceWindow_hpp
#define SequenceWindow_hpp

#include "Symbol.hpp"
#include <stdio.h>
#include <string>
#define READ_ALL (1 << 29)

class SequenceWindow {
public:
  unsigned long seqID;    // A unique number representing the whole sequence
  unsigned long readID;   // A unique number representing this particular read

  std::string sequenceName;

  unsigned long start; // where the window starts in the sequence

  symbol *seq; // The sequence of the window

  unsigned long length; // How many nucleotides are in this window

  unsigned long maxLength; // The largest length of sequence we can store

  void PrepareWindow(std::string seqName, unsigned long seqID,
                     unsigned long start);

  // Reads line from place into the window. Returns where it stopped when the
  // window is full, READ_ALL when the line is used up (or is a ';' comment)
  // and -1 when it is a '>' header.
  long long ReadLine(std::string line, long long place,
                     unsigned long long &total_seq_length);

  explicit SequenceWindow(unsigned long maxLength);
  ~SequenceWindow();
};

class CompareSequenceWindows {
public:
  bool operator()(SequenceWindow *lhs, SequenceWindow *rhs);
};

void ShuffleSequenceWindow(SequenceWindow *window);

#endif /* SequenceWindow_hpp */
