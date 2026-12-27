#pragma once

#include "surface-relief/schema/MultiscaleLandformEvaluation.hpp"
#include "surface-relief/schema/SurfaceProcessPointSample.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Physical input state for continuous geological surface material albedo and micro-optical evaluation.
struct GeologicalSurfaceOpticsQuery {
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    std::uint64_t planetSeed = 0U;
    double localElevationMeters = 0.0;
    double macroBaseElevationMeters = 0.0;
    double seaLevelElevationMeters = 0.0;
    double surfaceTemperatureKelvin = 288.0;
    double lithosphereThicknessMeters = 0.0;
    double liquidMassFraction = 0.0;
    double filterWidthMeters = 0.25;
    double localSlopeMagnitudeOverride = -1.0;
    bool hasAtmosphere = false;
    bool hasSurfaceHydrosphere = false;
    double environmentalLapseRateKelvinPerMeter = 0.0;
    bool hasNearbyWetBasin = false;
    bool isSubmerged = false;
    double heightAboveWaterlineMeters = 1.0e6;
    double wetDomainWeight = 0.0;
    SurfaceProcessPointSample process{};
    MultiscaleLandformEvaluation landform{};
};

} // namespace derivean::engine::surfaceExplorer
