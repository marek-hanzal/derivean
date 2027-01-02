#pragma once

#include "performance-benchmark/schema/BenchmarkConfiguration.hpp"
#include "performance-benchmark/schema/MetricDistributionSummary.hpp"
#include "performance-benchmark/schema/RegressionGateResult.hpp"
#include "planet-surface/schema/PlanetSurfaceGpuMemoryBreakdown.hpp"

#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

namespace derivean::application::benchmark {

// Per-segment performance breakdown along the fixed deterministic Seed 42 flight route.
struct BenchmarkSegmentSummary {
    std::string segmentName;
    std::uint32_t frameCount = 0U;
    MetricDistributionSummary cpuMilliseconds{};
    MetricDistributionSummary gpuMilliseconds{};
    MetricDistributionSummary allocationsPerFrame{};
    MetricDistributionSummary drawCallsPerFrame{};
};

// Complete measured benchmark artifact written to JSON and evaluated by the regression gate.
struct BenchmarkReport {
    std::uint32_t schemaVersion = 1U;
    std::string benchmarkName;
    std::string gitRevision;
    std::string platformKey;
    std::string gpuDriverName;
    std::string planetInitializationMode;
    BenchmarkConfiguration configuration{};

    double startupMilliseconds = 0.0;
    double warmupMilliseconds = 0.0;
    double measuredWallMilliseconds = 0.0;
    double routeStartLatitudeDegrees = 0.0;
    double routeStartLongitudeDegrees = 0.0;
    double routeStartWaterDepthMeters = 0.0;

    MetricDistributionSummary cpuMilliseconds{};
    MetricDistributionSummary cpuEncodeMilliseconds{};
    MetricDistributionSummary gpuMilliseconds{};
    MetricDistributionSummary allocationsPerFrame{};
    MetricDistributionSummary drawCallsPerFrame{};

    double meanOperatorNewAllocationsPerFrame = 0.0;
    double meanSdlAllocationsPerFrame = 0.0;
    double meanAllocatedBytesPerFrame = 0.0;

    std::size_t peakVideoMemoryBytes = 0U;
    render::world::PlanetSurfaceGpuMemoryBreakdown surfaceGpuMemoryBreakdown{};
    std::size_t spaceSkyGpuBytes = 0U;
    std::size_t thermalGlobeGpuBytes = 0U;
    std::size_t framebufferTargetGpuBytes = 0U;

    std::vector<BenchmarkSegmentSummary> segments;
    RegressionGateResult gateResult{};
};

} // namespace derivean::application::benchmark
