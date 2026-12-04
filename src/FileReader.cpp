//
//  FileReader.cpp
//  ultrax
//

#include "UltraError.hpp"
#include "FileReader.hpp"

FileReader::FileReader(std::string FASTAFilePath, int mWindows,
                       unsigned long mSeqLength, bool mthread) {
  maxWindows = mWindows;
  maxSeqLength = mSeqLength;
  multithread = mthread;
  format = FASTA;

  fastaReader = new FASTAReader(FASTAFilePath, maxWindows, maxSeqLength);
  fastaReader->multithread = multithread;
}

FileReader::~FileReader() {
  if (fastaReader) {
    delete fastaReader;
    fastaReader = nullptr;
  }
}

SequenceWindow *FileReader::GetReadyWindow() {
  if (format == FASTA)
    return fastaReader->GetReadyWindow();

  else {
    ThrowError("Error: invalid input format type");
  }

  return NULL;
}

bool FileReader::AddReadyWindow(SequenceWindow *window) {
  if (format == FASTA)
    return fastaReader->AddReadyWindow(window);

  return false;
}

SequenceWindow *FileReader::GetWaitingWindow() {
  if (format == FASTA)
    return fastaReader->GetWaitingWindow();

  return NULL;
}

bool FileReader::AddWaitingWindow(SequenceWindow *window) {
  if (format == FASTA)
    return fastaReader->AddWaitingWindow(window);

  return false;
}

bool FileReader::IsReading() {
  if (format == JSON) {
    return false;
  }

  return fastaReader->isReading;
}

bool FileReader::DoneReadingFile() {
  if (format == JSON) {
    return true;
  }

  return fastaReader->doneReadingFile;
}

void FileReader::SetIsReading(bool value) {
  if (format == FASTA)
    fastaReader->isReading = value;
}

unsigned long FileReader::ReadyWindowsSize() {
  if (format == FASTA)
    return fastaReader->readyWindows.size();

  return 0;
}

unsigned long FileReader::WaitingWindowsSize() {
  if (format == FASTA)
    return fastaReader->waitingWindows.size();

  return 0;
}

bool FileReader::FillWindows(size_t limit) {
  if (format == FASTA)
    return fastaReader->FillWindows(limit);

  else
    return true;
}
