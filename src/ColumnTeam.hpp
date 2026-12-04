//
//  ColumnTeam.hpp
//  ultraP
//
//  Threads that help one model compute its columns (see UModel::CalculateColumns).
//  The model's own thread calls Run with some work; the helpers that are in
//  the team at that moment (Help) join it, and work(arg, k, n) runs once on
//  each of the n threads (k = 0 on the model's thread), which share it out by
//  k. Run returns when every one has returned. Helpers join and leave
//  between runs: a run is shared only among those that joined it, so Run
//  never waits for one that left, and with none it just calls work(arg, 0, 1).
//
//  StreamScheduler lends its idle threads this way to the streams that are
//  running, which is what lets one stream go through a long satellite array
//  (which it must do alone, see StreamScheduler) on several cores. The
//  result does not depend on how many threads helped.
//

#ifndef ColumnTeam_hpp
#define ColumnTeam_hpp

#include <atomic>
#include <stddef.h>

// Fields that threads write apart are aligned to this, to be on cache lines
// of their own (128 bytes on Apple silicon).
const size_t CACHE_LINE_BYTES = 128;

class ColumnTeam {
public:
  typedef void (*Work)(void *arg, size_t k, size_t n);
  // Most threads in one run, the model's included (claim could count 2^30)
  static const int MAX_THREADS = 256;

  // The model's thread: runs work on itself and the helpers that join.
  void Run(Work work, void *arg);

  // A helper: joins the team's runs until Dismiss or Close (or *stop).
  // dismissal is Dismissals() when the helper chose this team: a Dismiss
  // since then sends it away at once.
  void Help(unsigned long long dismissal,
            const std::atomic<bool> *stop = nullptr);
  // Every helper leaves (after the run it is in); they may join again.
  void Dismiss();
  unsigned long long Dismissals() const {
    return dismissals.load(std::memory_order_acquire);
  }
  // Helpers may join (a stream started) / no more may, and those in the team
  // have left when Close returns.
  void Open();
  void Close();
  bool IsOpen() const { return open.load(std::memory_order_acquire); }

  int Helpers() const { return helpers.load(std::memory_order_acquire); }

  // Asks a helper to run task(arg) once, between runs (a later Post before
  // one took it replaces it). False if the team has no helper: the caller
  // does it.
  typedef void (*Task)(void *arg);
  bool Post(Task task, void *arg);

private:
  // A run is published in claim: its generation (high 32 bits), the helpers
  // that have joined it (bits 1..30) and whether joining is over (bit 0).
  // A helper joins with a compare-and-swap of the whole word, so it can only
  // join the run it saw, and only while it is open.
  alignas(CACHE_LINE_BYTES) std::atomic<unsigned long long> claim{0};
  // The run's generation once its threads are known (in threads)
  alignas(CACHE_LINE_BYTES) std::atomic<unsigned long long> go{0};
  alignas(CACHE_LINE_BYTES) std::atomic<int> finished{0}; // helpers done with the run
  Work work = nullptr; // set before claim is published
  void *arg = nullptr;
  size_t threads = 0;  // set before go is published
  unsigned long long generation = 0; // the model's thread only

  alignas(CACHE_LINE_BYTES) std::atomic<void *> taskArg{nullptr}; // a task posted
  std::atomic<Task> taskFn{nullptr};
  alignas(CACHE_LINE_BYTES) std::atomic<int> helpers{0};
  std::atomic<unsigned long long> dismissals{0};
  std::atomic<bool> open{false};
};

// Spins once (a hint to the core that this is a wait loop)
inline void SpinPause() {
#if defined(__aarch64__)
  __asm__ __volatile__("yield");
#elif defined(__x86_64__) || defined(__i386__)
  __asm__ __volatile__("pause");
#endif
}

#endif /* ColumnTeam_hpp */
