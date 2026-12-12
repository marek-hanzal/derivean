#include "formation/fn/PrecursorMantle.hpp"

#include "formation/constant/DuniteIsentropes.hpp"
#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <span>

namespace derivean::simulation::formation {
namespace {

using Isentrope = std::span<const DuniteSample>;

std::optional<DuniteSample> sampleDunite(Isentrope table, double pressurePascals) noexcept {
    const double pressure = pressurePascals * 1.0e-9;
    if (!(pressure >= 0.0 && pressure <= table.back().pressureGigapascals)) {
        return {};
    }
    // MeltScalingLaw holds density and energy at the lowest knot below 1 GPa.
    const auto upper = std::ranges::lower_bound(table, pressure, {}, &DuniteSample::pressureGigapascals);
    if (upper == table.begin()) {
        return *upper;
    }
    const auto& lower = *(upper - 1);
    const double fraction =
        (pressure - lower.pressureGigapascals) / (upper->pressureGigapascals - lower.pressureGigapascals);
    return DuniteSample{
        std::lerp(lower.densityKilogramsPerCubicMeter, upper->densityKilogramsPerCubicMeter, fraction), pressure,
        std::lerp(lower.internalEnergyJoulesPerKilogram, upper->internalEnergyJoulesPerKilogram, fraction)};
}

// Hydrostatic balance with increasing mass traversed inward, dm = -4 pi r² rho dr.
// Accumulate energy on that very same mass coordinate.
std::optional<MantleIntegral> integrate(Isentrope table, double mass, double silicateMass, double radius,
                                        unsigned subdivisions) noexcept {
    constexpr double gravityConstant = gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared;
    const double increment = silicateMass / subdivisions;
    const auto slope = [table, increment](double enclosed, MantleIntegral state) -> std::optional<MantleIntegral> {
        const auto material = sampleDunite(table, state.pressurePascals);
        if (!material || !(state.radiusMeters > 0.0)) {
            return {};
        }
        const double squaredRadius = state.radiusMeters * state.radiusMeters;
        const double columnMass = increment / (4.0 * std::numbers::pi * squaredRadius);
        return MantleIntegral{-columnMass / material->densityKilogramsPerCubicMeter,
                              columnMass * gravityConstant * enclosed / squaredRadius,
                              increment * material->internalEnergyJoulesPerKilogram};
    };
    const auto add = [](MantleIntegral state, MantleIntegral change, double weight) {
        return MantleIntegral{state.radiusMeters + weight * change.radiusMeters,
                              state.pressurePascals + weight * change.pressurePascals,
                              state.internalEnergyJoules + weight * change.internalEnergyJoules};
    };
    MantleIntegral state{radius, 0.0, 0.0};
    for (unsigned index = 0; index < subdivisions; ++index) {
        const double enclosed = mass - increment * index;
        const double middle = enclosed - 0.5 * increment;
        const auto first = slope(enclosed, state);
        if (!first) {
            return {};
        }
        const auto second = slope(middle, add(state, *first, 0.5));
        if (!second) {
            return {};
        }
        const auto third = slope(middle, add(state, *second, 0.5));
        if (!third) {
            return {};
        }
        const auto last = slope(enclosed - increment, add(state, *third, 1.0));
        if (!last) {
            return {};
        }
        state = add(state, add(add(*first, *last, 1.0), add(*second, *third, 1.0), 2.0), 1.0 / 6.0);
    }
    if (!(state.radiusMeters > 0.0 && state.radiusMeters < radius && state.pressurePascals > 0.0 &&
          state.pressurePascals <= table.back().pressureGigapascals * 1.0e9 && state.internalEnergyJoules > 0.0 &&
          std::isfinite(state.internalEnergyJoules))) {
        return {};
    }
    return state;
}

} // namespace

std::optional<MantleIntegral> integratePrecursorMantle(double massKilograms, double silicateMassKilograms,
                                                       double radiusMeters,
                                                       double entropyJoulesPerKilogramKelvin) noexcept {
    if (!(massKilograms > silicateMassKilograms && silicateMassKilograms > 0.0 && radiusMeters > 0.0 &&
          std::isfinite(massKilograms) && std::isfinite(radiusMeters))) {
        return {};
    }
    Isentrope table;
    if (entropyJoulesPerKilogramKelvin == hotMantleEntropyJoulesPerKilogramKelvin) {
        table = hotDunite;
    } else if (entropyJoulesPerKilogramKelvin == coldMantleEntropyJoulesPerKilogramKelvin) {
        table = coldDunite;
    } else {
        return {};
    }
    // Fixed quadrature independent of the display grid. See convergence checks in docs/architecture.md.
    return integrate(table, massKilograms, silicateMassKilograms, radiusMeters, 4096);
}

} // namespace derivean::simulation::formation
