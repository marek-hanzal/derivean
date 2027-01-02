#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <string_view>

namespace derivean::application::benchmark {

inline constexpr std::uint32_t benchmarkReportSchemaVersion = 1U;
inline constexpr std::string_view benchmarkCanonicalName = "seed42-fixed-route-5s";

// Fixed deterministic Seed 42 SandboxShowcase world configuration (initializes in < 0.2 s with zero external files
// while activating atmosphere, ocean waves, coastal shelf, Band A Sparse SDF, Band A 3D Surfels, Band B/C GPU
// meshlets, 4-cascade shadows, Visibility Buffer, GTAO, SDF GI, TAA, and HDR bloom).
inline constexpr std::uint64_t benchmarkPlanetSeed = 42U;
inline constexpr unsigned benchmarkSurfaceRefinements = 4U;
inline constexpr std::uint64_t benchmarkPlanetStepCount = 4'568U;
inline constexpr std::uint64_t benchmarkPlanetTargetStep = 4'568U;
inline constexpr double benchmarkMantlePotentialTemperatureKelvin = 1'620.0;

inline constexpr std::uint32_t benchmarkDefaultWidthPixels = 1280U;
inline constexpr std::uint32_t benchmarkDefaultHeightPixels = 720U;
inline constexpr std::uint32_t benchmarkDefaultWarmupFrameCount = 24U;
inline constexpr std::uint32_t benchmarkMaximumWarmupFrameCount = 120U;
inline constexpr double benchmarkMinimumGpuClockWarmupMilliseconds = 900.0;
inline constexpr std::uint32_t benchmarkDefaultMeasuredFrameCount = 300U;
inline constexpr double benchmarkRouteStepDeltaSeconds = 1.0 / 60.0;

inline constexpr std::size_t benchmarkRouteSegmentCount = 3U;
inline constexpr std::array<std::string_view, benchmarkRouteSegmentCount> benchmarkRouteSegmentNames{{
    "coastal-band-a-and-waves",
    "ridge-ascent-and-horizon-sweep",
    "interior-high-speed-streaming",
}};

inline constexpr double bytesPerMegabyteBinary = 1024.0 * 1024.0;

// Default relative + absolute-floor regression margins when generating a fresh baseline file.
inline constexpr double defaultCpuMedianRelativeMargin = 0.25;
inline constexpr double defaultCpuMedianAbsoluteFloorMilliseconds = 1.5;
inline constexpr double defaultCpuNinetyNinthRelativeMargin = 0.35;
inline constexpr double defaultCpuNinetyNinthAbsoluteFloorMilliseconds = 3.0;
inline constexpr double defaultGpuMedianRelativeMargin = 0.25;
inline constexpr double defaultGpuMedianAbsoluteFloorMilliseconds = 2.0;
inline constexpr double defaultGpuNinetyNinthRelativeMargin = 0.35;
inline constexpr double defaultGpuNinetyNinthAbsoluteFloorMilliseconds = 4.0;
inline constexpr double defaultVideoMemoryRelativeMargin = 0.05;
inline constexpr double defaultVideoMemoryAbsoluteFloorMegabytes = 2.0;
inline constexpr double defaultAllocationsRelativeMargin = 0.10;
inline constexpr double defaultAllocationsAbsoluteFloorCount = 10.0;
inline constexpr std::uint32_t defaultDrawCallMarginCount = 2U;

} // namespace derivean::application::benchmark
