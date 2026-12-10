/**
 * @file TPZParallelUtils.h
 *
 * @brief Defines useful utility functions related to multithreading for use in the NeoPZ library
 *
 * @ingroup util
 * (Note: this needs exactly one @defgroup somewhere)
 * @date Mar 2021
 * @author Francisco Orlandini
 * Contact: francisco.orlandini@gmail.com
 *
 */
#ifndef PZPARALLELUTILS_H
#define PZPARALLELUTILS_H
#include <vector>
#include <thread>
#include <atomic>
#include <complex>
#include <condition_variable>
#include <functional>
#include <mutex>
#include <algorithm>

namespace pzutils{
//!Sets number of mkl threads for current threads and return previous value
int SetNumThreadsLocalMKL(const int nt); //does nothing if not using mkl
/**based on: https://ideone.com/Z7zldb and netgen source code*/

/** This function aims to enable parallel for loops from first <= i < last
as in 
#pragma omp parallelfor.
It is the user responsability to use the necessary mutexes and locks.
*/
class ParallelPool {
public:
  static ParallelPool &Instance(){
    static ParallelPool pool(DefaultThreads() - 1);   // workers + calling thread
    return pool;
  }
  int NThreads() const { return (int)m_workers.size() + 1; }

  void Run(const int ibeg, const int iend, const std::function<void(int)> &f,
           const int nt, int chunk)
  {
    const int n = iend - ibeg;
    if(n <= 0) return;
    // serial: nested call from a worker, single thread requested, or tiny range
    if(t_in_pool || nt == 1 || n == 1 || m_workers.empty()){
      for(int i = ibeg; i < iend; i++) f(i);
      return;
    }
    std::lock_guard<std::mutex> one_job(m_run_mut);      // one job at a time
    const int maxw = (nt > 0 ? nt : NThreads()) - 1;
    const int nw = std::min({(int)m_workers.size(), maxw, n - 1});
    if(chunk <= 0) chunk = std::max(1, n / (8*(nw+1)));
    {
      std::lock_guard<std::mutex> lk(m_mut);
      m_f = &f; m_end = iend; m_chunk = chunk;
      m_next.store(ibeg, std::memory_order_relaxed);
      m_nactive = nw; m_pending = nw;
      ++m_generation;
    }
    m_cv_start.notify_all();

    const auto mkl = SetNumThreadsLocalMKL(1);           // same behaviour as before
    t_in_pool = true;  DoWork();  t_in_pool = false;
    SetNumThreadsLocalMKL(mkl);

    std::unique_lock<std::mutex> lk(m_mut);
    m_cv_done.wait(lk, [this]{ return m_pending == 0; });
  }

private:
  static int DefaultThreads(){
    if(const char *s = std::getenv("PZ_NUM_THREADS")) return std::max(1, std::atoi(s));
    return std::max(1u, std::thread::hardware_concurrency());
  }

  explicit ParallelPool(const int nworkers){
    for(int id = 0; id < nworkers; id++)
      m_workers.emplace_back([this, id]{ WorkerLoop(id); });
  }
  ~ParallelPool(){
    { std::lock_guard<std::mutex> lk(m_mut); m_stop = true; }
    m_cv_start.notify_all();
    for(auto &t : m_workers) t.join();
  }

  void DoWork(){
    const auto &f = *m_f;
    while(true){
      const int b = m_next.fetch_add(m_chunk, std::memory_order_relaxed);
      if(b >= m_end) break;
      const int e = std::min(b + m_chunk, m_end);
      for(int i = b; i < e; i++) f(i);
    }
  }

  void WorkerLoop(const int id){
    SetNumThreadsLocalMKL(1);        // workers never spawn MKL threads
    t_in_pool = true;
    uint64_t seen = 0;
    while(true){
      std::unique_lock<std::mutex> lk(m_mut);
      m_cv_start.wait(lk, [&]{ return m_stop || m_generation != seen; });
      if(m_stop) return;
      seen = m_generation;
      if(id >= m_nactive) continue;  // not needed for this job
      lk.unlock();
      DoWork();
      lk.lock();
      if(--m_pending == 0) m_cv_done.notify_one();
    }
  }

  std::vector<std::thread> m_workers;
  std::mutex m_mut, m_run_mut;
  std::condition_variable m_cv_start, m_cv_done;
  uint64_t m_generation{0};
  bool m_stop{false};
  const std::function<void(int)> *m_f{nullptr};
  int m_end{0}, m_chunk{1}, m_nactive{0}, m_pending{0};
  std::atomic<int> m_next{0};
  static inline thread_local bool t_in_pool{false};
};

// drop-in replacement, same signature as before
template<class TFunc>
void ParallelFor(int ibeg, int iend, const TFunc &f, const int nt = -1)
{
  const std::function<void(int)> func(std::cref(f));
  ParallelPool::Instance().Run(ibeg, iend, func, nt, -1);
}


/*based on
https://stackoverflow.com/questions/48794815/replacing-pragma-omp-atomic-with-c-atomics
and netgen source code
*/

template<typename T>
inline std::atomic<T> & AtomicCast (T & d)
{
  return reinterpret_cast<std::atomic<T>&> (d);
}
/** This function aims to enable atomic addition operation
as in 
#pragma omp atomic
a += b
*/

template<typename T>
inline void AtomicAdd( T & sum, T val )
{
  if constexpr (std::is_same_v<T,std::complex<float>> ||
                std::is_same_v<T,std::complex<double>> ||
                std::is_same_v<T,std::complex<long double>>){
    const auto real = val.real();
    AtomicAdd (reinterpret_cast<typename T::value_type(&)[2]>(sum)[0], real);
    const auto imag = val.imag();
    AtomicAdd (reinterpret_cast<typename T::value_type(&)[2]>(sum)[1], imag);
  }else{
    std::atomic<T> & asum = AtomicCast(sum);
    T current = asum.load();
    T desired{0};
    do{
      desired = current+val;
    }
    while (!asum.compare_exchange_weak(current, desired));
  }
}
  
}//namespace
#endif
