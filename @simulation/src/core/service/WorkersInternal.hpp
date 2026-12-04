#pragma once

#include "core/service/Workers.hpp"

#include <string>

#if defined(__x86_64__) || defined(_M_X64)
#include <immintrin.h>
#elif defined(_M_ARM64)
#include <intrin.h>
#endif

namespace derivean::core::detail {

inline void cpuPause() {
#if defined(__aarch64__)
    asm volatile("isb" ::: "memory");
#elif defined(_M_ARM64)
    __isb(_ARM64_BARRIER_SY);
#elif defined(__x86_64__) || defined(_M_X64)
    _mm_pause();
#endif
}

unsigned defaultPerformanceCores();
void applyWorkerThreadHints(WorkerQos qos, const std::string& baseName, unsigned index);

} // namespace derivean::core::detail
