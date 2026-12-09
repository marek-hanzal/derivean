#pragma once

#include "material-enthalpy/constant/ReferencePureIronEnthalpy.hpp"
#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "radial-segregation/constant/ReferenceRadialSegregation.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>

namespace derivean::simulation::mixtureCooling {

inline constexpr double referenceMixtureMassKilograms = 1.0;
inline constexpr double referenceMixtureInitialKelvin = phaseChange::dryPeridotitePhaseChange.liquidusKelvin;
inline constexpr double referenceMixtureMinimumKelvin = phaseChange::dryPeridotitePhaseChange.solidusKelvin;

// The same initial stock ratio as the radial settling comparison, normalized to one kilogram.
inline constexpr auto referenceSegregatingMaterials = radialSegregation::referenceRadialSegregation.material;
inline constexpr double referenceIronDensityContribution = radialSegregation::referenceRadialSegregation.dispersedVolumeFraction *
    referenceSegregatingMaterials.dispersedDensityKilogramsPerCubicMeter;
inline constexpr double referenceSilicateDensityContribution = (1.0 - radialSegregation::referenceRadialSegregation.dispersedVolumeFraction) *
    referenceSegregatingMaterials.carrierDensityKilogramsPerCubicMeter;
inline constexpr double referenceIronMassKilograms = referenceMixtureMassKilograms * referenceIronDensityContribution /
    (referenceIronDensityContribution + referenceSilicateDensityContribution);
inline constexpr std::array referenceIronSilicateMixture{
    MixtureConstituent{referenceIronMassKilograms, materialEnthalpy::referencePureIronEnthalpy},
    MixtureConstituent{referenceMixtureMassKilograms - referenceIronMassKilograms, {
        .solidSpecificHeatJoulesPerKilogramKelvin = thermalSphere::referenceThermalSphere.specificHeatCapacityJoulesPerKilogramKelvin,
        .liquidSpecificHeatJoulesPerKilogramKelvin = thermalSphere::referenceThermalSphere.specificHeatCapacityJoulesPerKilogramKelvin,
        .fusion = phaseChange::dryPeridotitePhaseChange,
    }},
};

} // namespace derivean::simulation::mixtureCooling
