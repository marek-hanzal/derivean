#pragma once

#include "atmosphere/constant/MolarMass.hpp"
#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {

// The initial solver uses bars and moles per bar. Stored columns already count moles.
[[nodiscard]] inline chemistry::ElementMasses gasElements(const std::array<double, gasCount>& amounts,
                                                          double molesPerUnit) noexcept {
    chemistry::ElementMasses elements{};
    elements[chemistry::hydrogen] =
        hydrogenMass * molesPerUnit *
        (2. * (amounts[molecularHydrogen] + amounts[water]) + amounts[atomicHydrogen] + amounts[hydroxyl]);
    elements[chemistry::carbon] = carbonMass * molesPerUnit * (amounts[carbonMonoxide] + amounts[carbonDioxide]);
    elements[chemistry::nitrogen] =
        nitrogenMass * molesPerUnit *
        (2. * amounts[molecularNitrogen] + amounts[atomicNitrogen] + amounts[nitrogenMonoxide]);
    elements[chemistry::oxygen] =
        oxygenMass * molesPerUnit *
        (amounts[water] + amounts[carbonMonoxide] + 2.0 * (amounts[carbonDioxide] + amounts[molecularOxygen]) +
         amounts[hydroxyl] + amounts[atomicOxygen] + amounts[nitrogenMonoxide]);
    return elements;
}

} // namespace derivean::simulation::atmosphere
