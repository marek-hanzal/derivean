#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Per-tile fluid channel sample emitted strictly when the local column carries authoritative fluid (molten silicate or
// liquid water + sea ice; zero global ocean plane).
struct ArchetypeFluidSample {
    bool hasFluid = false;
    double fluidSurfaceElevationMeters = 0.0;
    double fluidDepthMeters = 0.0;
    float fluidTemperatureKelvin = 0.0f;
    float fluidMeltFraction = 0.0f;
    float coolingCrustSkinFraction = 0.0f;
    float surfaceIceCoverFraction = 0.0f;
    float flowVelocityMetersPerSecond = 0.0f;
    glm::vec3 flowDirectionWorldUnit{0.0f, 0.0f, 0.0f};
    float aerationFraction = 0.0f;
    glm::vec3 opticalAbsorptionRgb{0.0f, 0.0f, 0.0f};
    bool isFallback = false;

    bool operator==(const ArchetypeFluidSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
