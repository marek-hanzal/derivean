#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"
#include "column-atmosphere/fn/AtmosphericRadiativeTransfer.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::columnBiosphere {

// Oxidizes destroyed terrestrial organic carbon back to atmospheric CO2 (C + O2 -> CO2) while atmospheric O2 is
// available, placing only any unoxidizable anoxic remainder into buriedOrganicCarbonMassKilograms. Preserves exact
// elemental C, redox O, and total mass conservation to machine precision. Returns oxidized carbon mass [kg C].
[[nodiscard]] inline double oxidizeOrBuryDestroyedVegetationCarbon(atmosphereState::PlanetAtmosphereState& atmosphere,
                                                                   double destroyedOrganicCarbonKilograms) noexcept {
    if (!(destroyedOrganicCarbonKilograms > 0.0)) {
        return 0.0;
    }
    constexpr double carbonFraction = atmosphereState::carbonMassFractionOfCarbonDioxide;
    constexpr double oxygenFraction = atmosphereState::oxygenMassFractionOfCarbonDioxide;
    const double availableOxygenKilograms = std::max(0.0, atmosphere.atmosphericOxygenMassKilograms);
    const double maximumOxidizableCarbonKilograms =
        (availableOxygenKilograms / oxygenFraction) * carbonFraction * (1.0 - 1.0e-12);
    const double oxidizedCarbonKilograms =
        std::min(destroyedOrganicCarbonKilograms, std::max(0.0, maximumOxidizableCarbonKilograms));
    if (oxidizedCarbonKilograms > 0.0) {
        const double returnedCarbonDioxideKilograms = oxidizedCarbonKilograms / carbonFraction;
        const double consumedOxygenKilograms =
            std::min(availableOxygenKilograms, std::max(0.0, returnedCarbonDioxideKilograms - oxidizedCarbonKilograms));
        atmosphere.atmosphericOxygenMassKilograms = std::max(0.0, availableOxygenKilograms - consumedOxygenKilograms);
        atmosphere.atmosphericCarbonDioxideMassKilograms += oxidizedCarbonKilograms + consumedOxygenKilograms;
    }
    const double buriedRemainderCarbonKilograms =
        std::max(0.0, destroyedOrganicCarbonKilograms - oxidizedCarbonKilograms);
    if (buriedRemainderCarbonKilograms > 0.0) {
        atmosphere.buriedOrganicCarbonMassKilograms += buriedRemainderCarbonKilograms;
    }
    return oxidizedCarbonKilograms;
}

// Clears living vegetation carbon on one destroyed column (e.g. bolide excavation, shock incineration, or lava burial),
// oxidizing it to atmospheric CO2 when O2 is present and refreshing hydrostatic Dalton partial pressures when enabled.
inline double oxidizeOrBuryColumnDestroyedVegetationCarbon(planetColumns::PlanetColumns& columns,
                                                           std::uint32_t cellIndex,
                                                           bool refreshHydrostaticPressures = true) noexcept {
    if (cellIndex >= columns.vegetationCarbonMassKilograms.size()) {
        return 0.0;
    }
    const double destroyedCarbonKilograms = columns.vegetationCarbonMassKilograms[cellIndex];
    if (!(destroyedCarbonKilograms > 0.0)) {
        return 0.0;
    }
    columns.vegetationCarbonMassKilograms[cellIndex] = 0.0;
    const double oxidizedCarbonKilograms =
        oxidizeOrBuryDestroyedVegetationCarbon(columns.atmosphere, destroyedCarbonKilograms);
    if (refreshHydrostaticPressures && oxidizedCarbonKilograms > 0.0 && columns.parameters.enableAtmosphere) {
        const double gravityMetersPerSecondSquared =
            std::max(columns.parameters.surfaceGravityMetersPerSecondSquared, 0.1);
        const double planetRadiusMeters = std::max(columns.parameters.referenceRadiusMeters, 1.0);
        const double surfaceAreaSquareMeters = 4.0 * std::numbers::pi * planetRadiusMeters * planetRadiusMeters;
        const double referenceTemperatureKelvin =
            cellIndex < columns.surfaceTemperatureKelvin.size()
                ? std::clamp(columns.surfaceTemperatureKelvin[cellIndex], 50.0, 6000.0)
                : 288.0;
        columnAtmosphere::refreshHydrostaticAtmosphereState(columns.atmosphere, gravityMetersPerSecondSquared,
                                                            surfaceAreaSquareMeters, referenceTemperatureKelvin);
    }
    return oxidizedCarbonKilograms;
}

} // namespace derivean::simulation::columnBiosphere
