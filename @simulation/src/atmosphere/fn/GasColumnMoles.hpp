#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"

#include <cmath>
#include <numeric>
#include <optional>

namespace derivean::simulation::atmosphere {

[[nodiscard]] inline std::optional<double> molesPerPascal(const InitialAtmosphere& gas) noexcept {
    const double mass = std::accumulate(gas.elements.begin(), gas.elements.end(), 0.);
    const double denominator = gas.meanMolarMassKilogramsPerMole * gas.surfacePressurePascals;
    if (!(gas.meanMolarMassKilogramsPerMole > 0.) || !(denominator > 0.)) {
        return {};
    }
    const double scale = mass / denominator;
    if (!(scale > 0.) || !std::isfinite(scale)) {
        return {};
    }
    return scale;
}

// The inherited well-mixed atmosphere supplies the independent species totals.
// Reduce actual molecular stocks, including on restore, before evaluating any reference energy.
[[nodiscard]] inline std::optional<std::array<double, gasCount>> gasColumnMoles(const InitialAtmosphere& gas) noexcept {
    const auto scale = molesPerPascal(gas);
    if (gas.columns.empty() || !scale) {
        return {};
    }
    std::array<double, gasCount> totals{};
    for (const auto& column : gas.columns) {
        for (std::size_t species = 0; species < gasCount; ++species) {
            const double quantity = column.gasMoles[species];
            if (!(quantity >= 0.)) {
                return {};
            }
            totals[species] += quantity;
        }
    }
    const auto& pressures = gas.partialPressuresPascals;
    const double pressure = std::accumulate(pressures.begin(), pressures.end(), 0.);
    if (!(std::abs(pressure - gas.surfacePressurePascals) <= 1.e-11 * gas.surfacePressurePascals)) {
        return {};
    }
    for (std::size_t species = 0; species < gasCount; ++species) {
        const double target = *scale * pressures[species];
        if (!std::isfinite(target) || !(std::abs(totals[species] - target) <= 1.e-11 * target)) {
            return {};
        }
    }
    return totals;
}

} // namespace derivean::simulation::atmosphere
