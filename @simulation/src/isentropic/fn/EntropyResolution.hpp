#pragma once
#include "isentropic/schema/EntropySample.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "mixture/schema/Composition.hpp"
#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::simulation::thermodynamics::isentropic {
inline constexpr double entropyRoundoff = 16 * std::numeric_limits<double>::epsilon();

[[nodiscard]] inline double entropyTolerance(double lower, double upper) {
    return entropyRoundoff * std::max(std::abs(lower), std::abs(upper));
}

// Use the magnitudes present before adding signed component entropies. The result can be zero.
[[nodiscard]] inline double transitionTolerance(const mixture::Composition& composition, const EntropySample& point) {
    world::CompensatedSum magnitude;
    for (std::size_t index = 0; index < point.equilibria.size(); ++index) {
        const auto& equilibrium = point.equilibria[index];
        const double lower = equilibrium.lower.specificEntropyJoulesPerKilogramKelvin;
        const double upper = equilibrium.upper ? equilibrium.upper->specificEntropyJoulesPerKilogramKelvin : lower;
        world::accumulate(magnitude, composition.constituents[index].kilograms * entropyTolerance(lower, upper));
    }
    return world::combined(magnitude) / composition.kilograms;
}

// Even if the weighted sums round to the same value, the constituent limits can certify
// a positive entropy change. All bound masses are positive.
[[nodiscard]] inline bool increasingContributions(const EntropySample& colder, const EntropySample& hotter) {
    bool increased = false;
    for (std::size_t index = 0; index < colder.equilibria.size(); ++index) {
        const auto& equilibrium = colder.equilibria[index];
        const double lower =
            (equilibrium.upper ? *equilibrium.upper : equilibrium.lower).specificEntropyJoulesPerKilogramKelvin;
        const double upper = hotter.equilibria[index].lower.specificEntropyJoulesPerKilogramKelvin;
        if (upper < lower) {
            return false;
        }
        increased |= upper > lower;
    }
    return increased;
}

// On a smooth branch T ds/dT = c_p. The branch secant supplies an independent scale even for
// zero entropy. At a boundary only the adjacent interior temperature is eligible, so the
// residual may span one measured entropy step instead of half a step.
[[nodiscard]] inline double adjacentTolerance(const EntropySample& colder, const EntropySample& hotter,
                                              double minimumKelvin, double maximumKelvin, double lower, double upper) {
    if (std::nextafter(minimumKelvin, maximumKelvin) != maximumKelvin) {
        return 0;
    }
    const double entropyChange =
        hotter.lowerEntropyJoulesPerKilogramKelvin - colder.upperEntropyJoulesPerKilogramKelvin;
    const double heatCapacityScale =
        maximumKelvin * (entropyChange / (hotter.temperatureKelvin - colder.temperatureKelvin));
    const bool atBoundary = minimumKelvin == colder.temperatureKelvin || maximumKelvin == hotter.temperatureKelvin;
    const double limit = atBoundary ? upper - lower : (upper - lower) / 2;
    return std::isfinite(heatCapacityScale) ? std::min(limit, entropyRoundoff * heatCapacityScale) : 0;
}
} // namespace derivean::simulation::thermodynamics::isentropic
