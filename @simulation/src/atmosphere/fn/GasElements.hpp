#pragma once

#include "atmosphere/schema/AtmosphereColumn.hpp"
#include "chemistry/constant/MolarMass.hpp"

namespace derivean::simulation::atmosphere {

inline constexpr double hydrogenMass = chemistry::kilogramsPerMole[chemistry::hydrogen];
inline constexpr double carbonMass = chemistry::kilogramsPerMole[chemistry::carbon];
inline constexpr double nitrogenMass = chemistry::kilogramsPerMole[chemistry::nitrogen];
inline constexpr double oxygenMass = chemistry::kilogramsPerMole[chemistry::oxygen];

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
