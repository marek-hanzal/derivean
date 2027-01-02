#pragma once

#include "performance-benchmark/constant/BenchmarkRouteConstants.hpp"

#include <cstdint>
#include <filesystem>
#include <optional>

namespace derivean::application::benchmark {

// Runtime options parsed from command-line arguments for the headless Seed 42 benchmark runner.
struct BenchmarkConfiguration {
    std::uint64_t planetSeed = benchmarkPlanetSeed;
    unsigned surfaceRefinements = benchmarkSurfaceRefinements;
    std::uint32_t resolutionWidthPixels = benchmarkDefaultWidthPixels;
    std::uint32_t resolutionHeightPixels = benchmarkDefaultHeightPixels;
    std::uint32_t warmupFrameCount = benchmarkDefaultWarmupFrameCount;
    std::uint32_t measuredFrameCount = benchmarkDefaultMeasuredFrameCount;
    std::filesystem::path outputReportPath = ".out/bench/latest.json";
    std::optional<std::filesystem::path> baselinePath{};
    std::optional<std::filesystem::path> archivePath{};
    bool enforceRegressionGate = true;
    bool updateBaselineFile = false;
    bool showHelpAndExit = false;
};

} // namespace derivean::application::benchmark
