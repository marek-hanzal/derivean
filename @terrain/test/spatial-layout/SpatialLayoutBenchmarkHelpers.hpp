#pragma once

#include <algorithm>
#include <chrono>
#include <cstdint>
#include <vector>

namespace derivean::terrain::test {

template <typename ValueType> inline void preventDeadCodeElimination(ValueType& value) noexcept {
    asm volatile("" : "+r,m"(value) : : "memory");
}

template <typename BenchmarkCallable>
[[nodiscard]] inline double measureMedianMilliseconds(BenchmarkCallable&& callable, std::uint32_t sampleCount = 5U) {
    auto warmupSink = callable();
    preventDeadCodeElimination(warmupSink);
    std::vector<double> elapsedMilliseconds(sampleCount, 0.0);
    for (std::uint32_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
        const auto startTime = std::chrono::steady_clock::now();
        auto result = callable();
        preventDeadCodeElimination(result);
        const auto endTime = std::chrono::steady_clock::now();
        elapsedMilliseconds[sampleIndex] = std::chrono::duration<double, std::milli>(endTime - startTime).count();
    }
    std::sort(elapsedMilliseconds.begin(), elapsedMilliseconds.end());
    return elapsedMilliseconds[sampleCount / 2U];
}

} // namespace derivean::terrain::test
