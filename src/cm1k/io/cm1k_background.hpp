#ifndef CM1K_BACKGROUND_HPP
#define CM1K_BACKGROUND_HPP

// Writes files while the model runs on. One thread per rank does the queued
// jobs in order. A job works on host memory and talks to the other ranks' jobs
// through comm(); it must not use Kokkos, whose device belongs to the main
// thread. All ranks submit the jobs that talk to each other in the same order.
// Needs MPI_THREAD_MULTIPLE (MPI_Init_thread).

#include "share/cm1k_comm.hpp"

#ifdef CM1K_HAVE_MPI

#include <condition_variable>
#include <deque>
#include <exception>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>

namespace cm1k {

class IoQueue {
public:
  static bool possible();                       // MPI was started for several threads
  explicit IoQueue(MPI_Comm comm);              // collective
  // Finishes the jobs. While an exception unwinds it leaves them: they may wait
  // for ranks that have failed, and the program is about to abort.
  ~IoQueue();
  IoQueue(const IoQueue&) = delete;
  IoQueue& operator=(const IoQueue&) = delete;

  MPI_Comm comm() const { return m_comm; }      // a copy of the communicator, for jobs only
  // Collective. Is there host memory for `bytes` more on every node? (bytes: of
  // all ranks together.) Waits for the earlier jobs if that can free enough.
  bool room(double bytes);
  void submit(std::function<void()> job);       // throws the error of an earlier job
  void wait();                                  // until all are done; throws the first error
  void check();                                 // throws the error of an earlier job, without waiting
  // Before an abort: drops the jobs that have not started, and gives the running
  // one some time to end, because it may use objects that are about to go.
  void abandon(double seconds = 30);

private:
  struct State {
    std::mutex mutex;
    std::condition_variable changed;
    std::deque<std::function<void()>> jobs;
    bool stop = false, busy = false;
    std::exception_ptr error;
  };
  static void work(const std::shared_ptr<State>& s);
  std::shared_ptr<State> m_state = std::make_shared<State>();
  std::thread m_thread;
  MPI_Comm m_comm = MPI_COMM_NULL, m_main = MPI_COMM_NULL;    // of the jobs; of the thread that submits them
  int m_ranks = 1, m_on_node = 1;
};

} // namespace cm1k

#endif
#endif
