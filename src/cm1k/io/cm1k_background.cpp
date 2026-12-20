#include "io/cm1k_background.hpp"

#ifdef CM1K_HAVE_MPI

#include <chrono>
#include <cstdio>
#include <fstream>
#include <string>

namespace cm1k {

bool IoQueue::possible() {
  int level = 0;
  MPI_Query_thread(&level);
  return level >= MPI_THREAD_MULTIPLE;
}

IoQueue::IoQueue(MPI_Comm comm) {
  if (!possible()) throw std::runtime_error("cm1k: background output needs MPI_THREAD_MULTIPLE");
  MPI_Comm_dup(comm, &m_comm);
  MPI_Comm_dup(comm, &m_main);
  MPI_Comm node;
  MPI_Comm_split_type(m_main, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node);
  MPI_Comm_size(node, &m_on_node);
  MPI_Comm_free(&node);
  MPI_Comm_size(m_main, &m_ranks);
  m_thread = std::thread(work, m_state);
}

IoQueue::~IoQueue() {
  if (std::uncaught_exceptions() > 0) { abandon(); m_thread.detach(); return; }
  {
    const std::lock_guard<std::mutex> lock(m_state->mutex);
    m_state->stop = true;
  }
  m_state->changed.notify_all();
  m_thread.join();
  if (m_state->error) std::fprintf(stderr, "cm1k: an error in background output was not reported\n");
  else { MPI_Comm_free(&m_comm); MPI_Comm_free(&m_main); }
}

void IoQueue::work(const std::shared_ptr<State>& s) {
  std::unique_lock<std::mutex> lock(s->mutex);
  while (true) {
    s->changed.wait(lock, [&] { return s->stop || !s->jobs.empty(); });
    if (s->jobs.empty()) return;
    {
      const auto job = std::move(s->jobs.front());
      s->jobs.pop_front();
      s->busy = true;
      lock.unlock();
      std::exception_ptr error;
      try { job(); } catch (...) { error = std::current_exception(); }
      lock.lock();
      if (error) { s->error = error; s->jobs.clear(); }
    }                                           // frees the job's memory before anybody hears that it is done
    s->busy = false;
    s->changed.notify_all();
    if (s->error) return;
  }
}

void IoQueue::check() {
  const std::lock_guard<std::mutex> lock(m_state->mutex);
  if (m_state->error) std::rethrow_exception(m_state->error);
}

void IoQueue::submit(std::function<void()> job) {
  check();
  {
    const std::lock_guard<std::mutex> lock(m_state->mutex);
    m_state->jobs.push_back(std::move(job));
  }
  m_state->changed.notify_all();
}

void IoQueue::wait() {
  std::unique_lock<std::mutex> lock(m_state->mutex);
  m_state->changed.wait(lock, [&] { return m_state->error || (m_state->jobs.empty() && !m_state->busy); });
  if (m_state->error) std::rethrow_exception(m_state->error);
}

void IoQueue::abandon(double seconds) {
  std::unique_lock<std::mutex> lock(m_state->mutex);
  m_state->stop = true;
  m_state->jobs.clear();
  m_state->changed.notify_all();
  m_state->changed.wait_for(lock, std::chrono::duration<double>(seconds), [&] { return !m_state->busy; });
}

namespace {
double available_memory() {                     // bytes of this node
  std::ifstream f("/proc/meminfo");
  std::string key, unit;
  double kb = 0;
  while (f >> key >> kb >> unit) if (key == "MemAvailable:") return kb*1024;
  return 0;
}
} // namespace

bool IoQueue::room(double bytes) {
  const double need = bytes/m_ranks*m_on_node;
  auto enough = [&] {                           // half stays for PnetCDF, MPI-IO and the page cache
    int ok = need < 0.5*available_memory();
    MPI_Allreduce(MPI_IN_PLACE, &ok, 1, MPI_INT, MPI_MIN, m_main);
    return ok != 0;
  };
  bool ok = enough();
  if (!ok) { wait(); ok = enough(); }
  return ok;
}

} // namespace cm1k

#endif
