#pragma once

#include "vector/schema/Vector3Double.hpp"

namespace derivean::engine::multiscaleField {

// Macro simulation truth sampled at a planetary surface point and consumed by the pure multiscale field hierarchy.
struct PlanetaryTruthSample {
    double elevationAboveSeaLevelMeters = 0.0;
    double surfaceSlopeTangent = 0.0;
    double regionalReliefMeters = 0.0;
    double tectonicStrainRate = 0.0;
    double crustalThicknessMeters = 32'000.0;
    double annualPrecipitationMeters = 0.8;
    double surfaceRunoffIntensity = 0.0;
    double sedimentThicknessMeters = 0.0;
    double lithifiedStrataFraction = 0.0;
    double surfaceTemperatureKelvin = 288.15;
    double waterDepthMeters = 0.0;
    core::Vector3Double surfaceUnitNormal{0.0, 1.0, 0.0};
    core::Vector3Double macroStrikeTangent{0.0, 0.0, 0.0};
    double brittleDamageFraction = 0.0;
    double planetaryRotationSign = 1.0;

    bool operator==(const PlanetaryTruthSample&) const = default;
};

} // namespace derivean::engine::multiscaleField
