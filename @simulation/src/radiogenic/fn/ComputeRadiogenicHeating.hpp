#pragma once

#include "radiogenic/schema/RadiogenicHeating.hpp"

#include <cmath>
#include <numbers>
#include <optional>

namespace derivean::simulation::radiogenic {

// One isolated parent, constant deposited heat per decay and fixed reference mass.
// Activity and heat production follow the same exponential (Curtiss 1949, equations 2–3,
// docs/credits.md). The caller supplies the initial power. Daughter heating is excluded.
[[nodiscard]] inline std::optional<RadiogenicHeating> computeRadiogenicHeating(double initialPowerWattsPerKilogram,
                                                                               double halfLifeSeconds,
                                                                               double durationSeconds) noexcept {
    if (!std::isfinite(initialPowerWattsPerKilogram) || initialPowerWattsPerKilogram < 0.0 ||
        !std::isfinite(halfLifeSeconds) || halfLifeSeconds <= 0.0 || !std::isfinite(durationSeconds) ||
        durationSeconds < 0.0) {
        return std::nullopt;
    }
    const double exponent = std::numbers::ln2 * durationSeconds / halfLifeSeconds;
    // Integral of exp(-lambda * t). Use the duration for a vanishing exponent and
    // the half-life form for long intervals where the duration ratio can overflow.
    double integratedSeconds = durationSeconds;
    if (exponent > 0.0) {
        const double decayedFraction = -std::expm1(-exponent);
        integratedSeconds = exponent <= 1.0 ? durationSeconds * (decayedFraction / exponent)
                                            : halfLifeSeconds * (decayedFraction / std::numbers::ln2);
    }
    const double energyJoulesPerKilogram = initialPowerWattsPerKilogram * integratedSeconds;
    if (!std::isfinite(energyJoulesPerKilogram)) {
        return std::nullopt;
    }
    return RadiogenicHeating{initialPowerWattsPerKilogram * std::exp(-exponent), energyJoulesPerKilogram};
}

} // namespace derivean::simulation::radiogenic
