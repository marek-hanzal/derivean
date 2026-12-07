#pragma once

#include <array>
#include <cstdint>

namespace derivean::simulation::planet {

inline constexpr std::uint32_t kElevationHistogramBinCount = 16U;

struct ElevationHistogram {
    double minimumElevationMeters = 0.0;
    double maximumElevationMeters = 0.0;
    double meanElevationMeters = 0.0;
    double percentile10ElevationMeters = 0.0;
    double percentile50ElevationMeters = 0.0;
    double percentile90ElevationMeters = 0.0;
    double totalSurfaceAreaFraction = 0.0;
    std::array<double, kElevationHistogramBinCount> binAreaFractions{};
    std::array<double, kElevationHistogramBinCount> binCenterElevationsMeters{};
};

} // namespace derivean::simulation::planet
