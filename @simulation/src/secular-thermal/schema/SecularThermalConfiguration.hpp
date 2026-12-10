#pragma once

#include "gravity/constant/StandardGravity.hpp"
#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::simulation::secularThermal {

// Configuration for the Earth-structure secular planetary thermal and mantle convection model.
// The internal shell masses, 670 km upper-mantle depth, and 3,480 km iron-core radius follow PREM Earth values,
// so planetRadiusMeters must strictly exceed minimumSupportedPlanetRadiusMeters (4,150 km = core + upper mantle).
struct SecularThermalConfiguration {
    std::uint64_t impactSeed = postImpact::referenceImpactThermalSeed;
    std::uint32_t subdivisionLevel = sphere::standardPlanetarySubdivisionLevel;
    double planetRadiusMeters = planetReferenceRadiusMeters;
    double surfaceGravityMetersPerSecondSquared = gravity::standardGravityMetersPerSecondSquared;
    double maximumSecularStepYears = 5.0e6;
    bool enableRadiogenicHeating = true;
    bool enableCoreHeatFlux = true;
    bool enableEvolvingSolarConstant = true;
    bool enableMantleConvection = true;
    interior::PlanetInteriorConfiguration interiorConfiguration{};
};

} // namespace derivean::simulation::secularThermal
