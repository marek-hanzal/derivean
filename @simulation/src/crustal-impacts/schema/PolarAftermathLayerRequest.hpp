#pragma once

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

struct PolarAftermathLayerRequest {
    std::uint64_t craterSeed = 0U;
    std::uint64_t raySeed = 0U;
    std::uint64_t layerSalt = 0U;
    double normalizedRadius = 0.0;
    double azimuthRadians = 0.0;
    double normalizedAzimuthUnit = -1.0;
    double minimumNormalizedRadius = 0.0;
    double maximumNormalizedRadius = 0.0;
    std::uint32_t radialRingCount = 1U;
    double innerOccupancy = 0.0;
    double outerOccupancy = 0.0;
    double rimRadiusMeters = 0.0;
    double inverseRimRadiusMeters = 0.0;
    double effectiveRimMeters = 0.0;
    double reliefExposure = 0.0;
    double maximumBoulderDiameterMeters = 0.0;
    double sizeScale = 1.0;
    bool isSecondaryPit = false;
};

} // namespace derivean::simulation::crustalImpacts
