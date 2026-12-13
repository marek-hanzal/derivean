#pragma once

#include "silicate-strength/schema/CrystalContactFractions.hpp"

#include <algorithm>

namespace derivean::simulation::planet {

// For a validated melt mass fraction in [0, 1], approximate connected area by
// crystal excess above the viscosity transition of Monteux et al. (2016), §3.1.
// Compute each share directly so neither small complement is lost to rounding.
[[nodiscard]] constexpr CrystalContactFractions crystalContactFractions(double meltMassFraction) noexcept {
    constexpr double disconnectionMeltFraction = 0.4;
    return {std::max(0., disconnectionMeltFraction - meltMassFraction) / disconnectionMeltFraction,
            std::min(disconnectionMeltFraction, meltMassFraction) / disconnectionMeltFraction};
}

} // namespace derivean::simulation::planet
