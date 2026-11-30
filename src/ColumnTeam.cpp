//
//  ColumnTeam.cpp
//  ultraP
//

#include "ColumnTeam.hpp"

#include <chrono>
#include <thread>

const int ColumnTeam::MAX_THREADS;

namespace {

// A helper spins between runs (the next usually follows within microseconds,
// a commit can take milliseconds) for this long before it starts sleeping
// for SLEEP_MICROSECONDS at a time. It does not yield: on some systems that
// lowers its priority for a while, and it would then miss runs.
const double SPIN_SECONDS = 0.005;
const int SLEEP_MICROSECONDS = 50;
// How long Run waits for the helpers in the team to join: one that is
// sleeping (or not on a core) is left out of that run.
const double JOIN_SECONDS = 20e-6;

inline double Now() {
  return std::chrono::duration<double>(
             std::chrono::steady_clock::now().time_since_epoch())
      .count();
}

// Spins between looks at the clock: while Run waits for helpers to join,
// and while a helper waits for a run.
const int JOIN_SPINS = 64;
const int IDLE_SPINS = 256;

const unsigned long long CLOSED = 1;
const unsigned long long JOINED = 2; // one helper, in claim
const unsigned long long LOW = 0xffffffffULL;

// The helpers that have joined the run published in claim c
inline int Joined(unsigned long long c) { return (int)((c & LOW) >> 1); }

} // namespace

void ColumnTeam::Run(Work w, void *a) {
  const int h = helpers.load(std::memory_order_acquire);
  if (h == 0) {
    w(a, 0, 1);
    return;
  }
  // Every helper of the last run has finished it, so none uses work or arg.
  work = w;
  arg = a;
  finished.store(0, std::memory_order_relaxed);
  if (((++generation) & LOW) == 0)
    ++generation;
  const unsigned long long gen = (generation & LOW) << 32;
  claim.store(gen, std::memory_order_release);
  // Wait (briefly) for the helpers to join, then close the run to others.
  unsigned long long c = claim.load(std::memory_order_acquire);
  if (Joined(c) < h) {
    const double until = Now() + JOIN_SECONDS;
    while (Joined(c) < h) {
      for (int s = 0; s < JOIN_SPINS; ++s)
        SpinPause();
      c = claim.load(std::memory_order_acquire);
      if (Now() > until)
        break;
    }
  }
  while (!claim.compare_exchange_weak(c, c | CLOSED, std::memory_order_acq_rel,
                                      std::memory_order_acquire)) {
  }
  const int joined = Joined(c);
  threads = (size_t)joined + 1;
  go.store(gen, std::memory_order_release);
  w(a, 0, (size_t)joined + 1);
  while (finished.load(std::memory_order_acquire) < joined)
    SpinPause();
}

void ColumnTeam::Help(const std::atomic<bool> *stop) {
  if (!open.load(std::memory_order_acquire))
    return;
  helpers.fetch_add(1, std::memory_order_acq_rel);
  const unsigned long long dismissal =
      dismissals.load(std::memory_order_acquire);
  unsigned long long last = 0;   // the generation of the last run it joined
  unsigned long long latest = 0; // and of the last it saw
  double idleSince = Now();
  int spins = 0;
  while (open.load(std::memory_order_acquire) &&
         dismissals.load(std::memory_order_acquire) == dismissal &&
         (stop == nullptr || !stop->load(std::memory_order_acquire))) {
    void *task = taskArg.load(std::memory_order_acquire);
    if (task != nullptr &&
        taskArg.compare_exchange_strong(task, nullptr,
                                        std::memory_order_acq_rel)) {
      taskFn.load(std::memory_order_acquire)(task);
      idleSince = Now();
      continue;
    }
    unsigned long long c = claim.load(std::memory_order_acquire);
    const unsigned long long gen = c & ~LOW;
    if (gen != latest) { // a run (it may have missed it): runs go on
      latest = gen;
      idleSince = Now();
    }
    if (gen == 0 || gen == last || (c & CLOSED) ||
        Joined(c) >= MAX_THREADS - 1) {
      SpinPause();
      if (++spins == IDLE_SPINS) {
        spins = 0;
        if (Now() - idleSince > SPIN_SECONDS)
          std::this_thread::sleep_for(
              std::chrono::microseconds(SLEEP_MICROSECONDS));
      }
      continue;
    }
    if (!claim.compare_exchange_weak(c, c + JOINED, std::memory_order_acq_rel,
                                     std::memory_order_acquire))
      continue;
    last = gen;
    const size_t k = (size_t)Joined(c) + 1;
    // The model's thread closes the run and publishes its threads at once
    while (go.load(std::memory_order_acquire) != gen)
      SpinPause();
    work(arg, k, threads);
    finished.fetch_add(1, std::memory_order_acq_rel);
    idleSince = Now();
  }
  helpers.fetch_sub(1, std::memory_order_acq_rel);
}

bool ColumnTeam::Post(Task task, void *arg) {
  if (helpers.load(std::memory_order_acquire) == 0)
    return false;
  taskFn.store(task, std::memory_order_release);
  taskArg.store(arg, std::memory_order_release);
  return true;
}

void ColumnTeam::Dismiss() {
  dismissals.fetch_add(1, std::memory_order_acq_rel);
}

void ColumnTeam::Open() { open.store(true, std::memory_order_release); }

void ColumnTeam::Close() {
  open.store(false, std::memory_order_release);
  while (helpers.load(std::memory_order_acquire) > 0)
    std::this_thread::yield();
}
