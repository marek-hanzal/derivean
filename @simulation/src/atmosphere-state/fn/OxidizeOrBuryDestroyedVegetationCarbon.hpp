#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "atmosphere-state/schema/PlanetAtmosphereState.hpp"

#include <algorithm>

namespace derivean::simulation::atmosphereState {

// Oxidizes destroyed terrestrial organic carbon back to atmospheric CO2 (C + O2 -> CO2) while atmospheric O2 is
// available, placing only any unoxidizable anoxic remainder into buriedOrganicCarbonMassKilograms. Preserves exact
// elemental C, redox O, and total mass conservation to machine precision. Returns oxidized carbon mass [kg C].
[[nodiscard]] inline double oxidizeOrBuryDestroyedVegetationCarbon(PlanetAtmosphereState& atmosphere,
                                                                   double destroyedOrganicCarbonKilograms) noexcept {
    if (!(destroyedOrganicCarbonKilograms > 0.0)) {
        return 0.0;
    }
    constexpr double carbonFraction = carbonMassFractionOfCarbonDioxide;
    constexpr double oxygenFraction = oxygenMassFractionOfCarbonDioxide;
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

} // namespace derivean::simulation::atmosphereState
