#pragma once

#include "material-enthalpy/constant/ReferencePureIronEnthalpy.hpp"
#include "mixture-cooling/schema/MixtureConstituent.hpp"
#include "thermal-sphere/constant/ReferenceThermalSphere.hpp"

#include <array>

namespace derivean::simulation::mixtureCooling {

inline constexpr double referenceMixtureMassKilograms = 1.0;
inline constexpr double referenceMixtureInitialKelvin = phaseChange::dryPeridotitePhaseChange.liquidusKelvin;
inline constexpr double referenceMixtureMinimumKelvin = phaseChange::dryPeridotitePhaseChange.solidusKelvin;

// Reference magma-ocean metal volume fraction (Höink, Schmalzl & Hansen 2006, Table 1) and molten iron density
// (Ricard et al. 2009, Table 1), normalized to one kilogram.
inline constexpr double referenceDispersedIronVolumeFraction = 0.13;
inline constexpr double referenceMoltenIronDensityKilogramsPerCubicMeter = 7'000.0;
inline constexpr double referenceIronDensityContribution =
    referenceDispersedIronVolumeFraction * referenceMoltenIronDensityKilogramsPerCubicMeter;
inline constexpr double referenceSilicateDensityContribution =
    (1.0 - referenceDispersedIronVolumeFraction) * thermalSphere::referenceThermalSphere.densityKilogramsPerCubicMeter;
inline constexpr double referenceIronMassKilograms =
    referenceMixtureMassKilograms * referenceIronDensityContribution /
    (referenceIronDensityContribution + referenceSilicateDensityContribution);
inline constexpr std::array referenceIronSilicateMixture{
    MixtureConstituent{referenceIronMassKilograms, materialEnthalpy::referencePureIronEnthalpy},
    MixtureConstituent{referenceMixtureMassKilograms - referenceIronMassKilograms,
                       {
                           .solidSpecificHeatJoulesPerKilogramKelvin =
                               thermalSphere::referenceThermalSphere.specificHeatCapacityJoulesPerKilogramKelvin,
                           .liquidSpecificHeatJoulesPerKilogramKelvin =
                               thermalSphere::referenceThermalSphere.specificHeatCapacityJoulesPerKilogramKelvin,
                           .fusion = phaseChange::dryPeridotitePhaseChange,
                       }},
};

} // namespace derivean::simulation::mixtureCooling
