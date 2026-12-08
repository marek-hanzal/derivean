#pragma once

#include "mixture-cooling/constant/ReferenceIronSilicateMixture.hpp"
#include "settling-enthalpy/schema/CoupledSettlingConfiguration.hpp"

namespace derivean::simulation::settlingEnthalpy {

inline constexpr CoupledSettlingConfiguration referenceCoupledSettling{
    .sphere = radialSegregation::referenceRadialSegregation,
    .dispersedEnthalpy = mixtureCooling::referenceIronSilicateMixture[0].enthalpy,
    .carrierEnthalpy = mixtureCooling::referenceIronSilicateMixture[1].enthalpy,
    .referenceTemperatureKelvin = mixtureCooling::referenceMixtureMinimumKelvin,
    .initialInnerTemperatureKelvin = mixtureCooling::referenceMixtureInitialKelvin,
    .initialOuterTemperatureKelvin = mixtureCooling::referenceMixtureInitialKelvin,
};

} // namespace derivean::simulation::settlingEnthalpy
