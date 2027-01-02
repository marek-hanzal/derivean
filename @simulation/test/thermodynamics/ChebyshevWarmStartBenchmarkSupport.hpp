// Shared median timing helper for Issue #878 Chebyshev / Tensor warm-start benchmark suites.
#pragma once

#include <algorithm>
#include <chrono>
#include <cstddef>
#include <vector>

namespace derivean::simulation::test {

template <typename CallbackType>
[[nodiscard]] inline double medianBenchmarkMilliseconds(int repetitions, CallbackType&& callback) {
    std::vector<double> samples{};
    samples.reserve(static_cast<std::size_t>(repetitions));
    volatile double sink = 0.0;
    for (int repetition = 0; repetition < repetitions; ++repetition) {
        const auto started = std::chrono::steady_clock::now();
        sink += callback();
        samples.push_back(
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count());
    }
    static_cast<void>(sink);
    std::ranges::sort(samples);
    return samples[samples.size() / 2U];
}

} // namespace derivean::simulation::test
