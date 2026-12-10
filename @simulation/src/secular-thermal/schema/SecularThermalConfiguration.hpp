#pragma once

#include "interior/type/PlanetInteriorConfiguration.hpp"
#include "post-impact-planet-initial-state/constant/PostImpactThermalSeed.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"

#include <cstdint>

namespace derivean::simulation::secularThermal {

struct SecularThermalConfiguration {
    std::uint64_t impactSeed = postImpact::referenceImpactThermalSeed;
    std::uint32_t subdivisionLevel = sphere::standardPlanetarySubdivisionLevel;
    double planetRadiusMeters = planetReferenceRadiusMeters;
    double maximumSecularStepYears = 5.0e6;
    bool enableRadiogenicHeating = true;
    bool enableCoreHeatFlux = true;
    bool enableEvolvingSolarConstant = true;
    interior::PlanetInteriorConfiguration interiorConfiguration{};
};

} // namespace derivean::simulation::secularThermal
