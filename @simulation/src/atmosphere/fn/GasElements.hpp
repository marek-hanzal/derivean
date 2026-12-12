#pragma once

#include "atmosphere/constant/MolarMass.hpp"
#include "atmosphere/schema/AtmosphereColumn.hpp"

namespace derivean::simulation::atmosphere {

// The initial solver uses bars and moles per bar. Stored columns already count moles.
[[nodiscard]] inline chemistry::ElementMasses gasElements(const std::array<double, gasCount>& amounts,
                                                          double molesPerUnit) noexcept {
    chemistry::ElementMasses elements{};
    elements[chemistry::hydrogen] = 2.0 * hydrogenMass * molesPerUnit * (amounts[molecularHydrogen] + amounts[water]);
    elements[chemistry::carbon] = carbonMass * molesPerUnit * (amounts[carbonMonoxide] + amounts[carbonDioxide]);
    elements[chemistry::nitrogen] = 2.0 * nitrogenMass * molesPerUnit * amounts[molecularNitrogen];
    elements[chemistry::oxygen] =
        oxygenMass * molesPerUnit *
        (amounts[water] + amounts[carbonMonoxide] + 2.0 * (amounts[carbonDioxide] + amounts[molecularOxygen]));
    return elements;
}

} // namespace derivean::simulation::atmosphere
