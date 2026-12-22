#pragma once

#include "surface-relief/constant/MagmaOceanCrustConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Input physical state for evaluating the horizon-unified world-fixed basaltic magma-ocean crust field.
// Activates strictly where authoritative simulation/flow state is genuinely molten silicate above solidus
// with mobile depth and percolating melt fraction; returns exact zero perturbation on all cold solid rock.
struct MagmaOceanCrustQuery {
    glm::dvec3 surfaceDirectionUnit{0.0, 1.0, 0.0};
    double planetRadiusMeters = 6'371'000.0;
    double bulkTemperatureKelvin = 0.0;
    double solidusTemperatureKelvin = defaultMagmaCrustSolidusKelvin;
    double liquidusTemperatureKelvin = defaultMagmaCrustLiquidusKelvin;
    double mobileDepthMeters = 0.0;
    double liquidMassFraction = 0.0;
    double meltPercolationThreshold = 0.40;
    double elapsedSeconds = 0.0;
    double filterWidthMeters = 0.25;
    std::uint64_t worldCrustSeed = 0U;
    bool hasNearbyMoltenFluid = false;
    bool photometricAreaAverageOnly = false;
};

} // namespace derivean::engine::surfaceExplorer
