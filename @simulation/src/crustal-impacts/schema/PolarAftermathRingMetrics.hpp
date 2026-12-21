#pragma once

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Precomputed per-ring polar cell metrics for crater aftermath strewn boulders and secondary pits.
struct PolarAftermathRingMetrics {
    double radialProgress = 0.0;
    double sectorWidthRadians = 0.0;
    double sectorArcWidthNormalized = 0.0;
    double baseOccupancyThreshold = 0.0;
    double boulderRadialDecay = 1.0;
    std::uint32_t sectorCount = 8U;
};

} // namespace derivean::simulation::crustalImpacts
