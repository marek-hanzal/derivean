#pragma once

#include "atmosphere/constant/FormationEnthalpy.hpp"

#include <cmath>
#include <optional>

namespace derivean::simulation::atmosphere {

[[nodiscard]] inline std::optional<double> standardFormationEnthalpyJoules(
    const std::array<double, gasCount>& gasMoles) noexcept {
    double total = 0.;
    for (std::size_t species = 0; species < gasCount; ++species) {
        if (!(gasMoles[species] >= 0.)) {
            return {};
        }
        total += gasMoles[species] * formationEnthalpyJoulesPerMole[species];
    }
    if (!std::isfinite(total)) {
        return {};
    }
    return total;
}

} // namespace derivean::simulation::atmosphere
