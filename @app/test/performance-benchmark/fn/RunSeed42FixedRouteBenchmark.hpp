#pragma once

#include "performance-benchmark/schema/BenchmarkConfiguration.hpp"
#include "performance-benchmark/schema/BenchmarkReport.hpp"

#include <expected>
#include <string>

namespace derivean::application::benchmark {

// Executes the deterministic headless Seed 42 fixed-route benchmark and returns full timing, GPU, VRAM,
// per-frame heap allocation, and draw-call metrics.
[[nodiscard]] std::expected<BenchmarkReport, std::string> runSeed42FixedRouteBenchmark(
    const BenchmarkConfiguration& configuration);

} // namespace derivean::application::benchmark
