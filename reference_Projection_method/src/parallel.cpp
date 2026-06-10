#include "parallel.hpp"

#include <Eigen/Core>

#include <algorithm>
#include <atomic>
#include <thread>

#ifdef QTENSOR_USE_OPENMP
#include <omp.h>
#endif

namespace qtensor {
namespace {

std::atomic<int> configured_workers{1};
std::atomic<bool> operator_parallel_enabled{false};

int resolve_worker_count(int workers) {
    if (workers > 0) {
        return workers;
    }
#ifdef QTENSOR_USE_OPENMP
    const int openmp_workers = omp_get_max_threads();
    if (openmp_workers > 0) {
        return openmp_workers;
    }
#endif
    const unsigned hardware_workers = std::thread::hardware_concurrency();
    return std::max(1, static_cast<int>(hardware_workers));
}

}  // namespace

void configure_parallel_runtime(int workers, bool parallel_operator) {
    const int resolved_workers = resolve_worker_count(workers);
    configured_workers.store(resolved_workers, std::memory_order_relaxed);
    operator_parallel_enabled.store(parallel_operator, std::memory_order_relaxed);

    Eigen::setNbThreads(resolved_workers);
#ifdef QTENSOR_USE_OPENMP
    omp_set_dynamic(0);
    omp_set_num_threads(resolved_workers);
#endif
}

int parallel_runtime_workers() {
    return configured_workers.load(std::memory_order_relaxed);
}

int operator_runtime_workers() {
    return operator_parallel_enabled.load(std::memory_order_relaxed)
               ? configured_workers.load(std::memory_order_relaxed)
               : 1;
}

const char* parallel_runtime_backend() {
#ifdef QTENSOR_USE_OPENMP
    return "OpenMP";
#else
    return "serial";
#endif
}

}  // namespace qtensor
