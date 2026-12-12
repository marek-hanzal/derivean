#include "interior/fn/MantleHydrostatics.hpp"

#include "gravity/fn/GravityAt.hpp"
#include "interior/fn/MantleThermodynamics.hpp"

#include <cmath>
#include <limits>
#include <numbers>
#include <numeric>

namespace derivean::simulation::interior {
namespace {

HydrostaticState compressedBy(HydrostaticState state, double pressureChange) noexcept {
    const double density = state.densityKilogramsPerCubicMeter;
    const auto melt = evaluateMelt(density, state.temperatureKelvin);
    // At fixed entropy d(rho)/dP = rho / Ks and dT/dP = T alpha / (rho cp).
    return {0.0, pressureChange * density / melt.adiabaticBulkModulusPascals,
            pressureChange * state.temperatureKelvin * melt.thermalExpansionPerKelvin /
                (density * melt.heatCapacityJoulesPerKilogramKelvin)};
}

HydrostaticState displaced(HydrostaticState state, HydrostaticState increment, double weight) noexcept {
    return {state.enclosedMassKilograms + increment.enclosedMassKilograms * weight,
            state.densityKilogramsPerCubicMeter + increment.densityKilogramsPerCubicMeter * weight,
            state.temperatureKelvin + increment.temperatureKelvin * weight};
}

// Classical fourth-order Runge–Kutta over pressure or radius, including the step in each increment.
template <typename Increment>
HydrostaticState advance(HydrostaticState state, double start, double step, Increment increment) noexcept {
    const double middle = start + 0.5 * step;
    const auto first = increment(state, start, step);
    const auto second = increment(displaced(state, first, 0.5), middle, step);
    const auto third = increment(displaced(state, second, 0.5), middle, step);
    const auto last = increment(displaced(state, third, 1.0), start + step, step);
    const auto sum = displaced(displaced(displaced(first, second, 2.0), third, 2.0), last, 1.0);
    return displaced(state, sum, 1.0 / 6.0);
}

HydrostaticState radialIncrement(HydrostaticState state, double radius, double step) noexcept {
    const double columnMass = step * state.densityKilogramsPerCubicMeter;
    auto change = compressedBy(state, -columnMass * gravity::gravityAt(radius, state.enclosedMassKilograms));
    change.enclosedMassKilograms = 4.0 * std::numbers::pi * radius * radius * columnMass;
    return change;
}

} // namespace

HydrostaticState compressReference(HydrostaticState state, double pressureChangePascals) noexcept {
    constexpr double maximumIncrementPascals = 1.e8;
    if (!(pressureChangePascals > 0. && pressureChangePascals <= 140.e9)) {
        return {};
    }
    const auto count = static_cast<unsigned>(std::ceil(pressureChangePascals / maximumIncrementPascals));
    for (unsigned index = 0; index < count; ++index) {
        state = advance(state, 0., pressureChangePascals / count, [](HydrostaticState input, double, double change) {
            return compressedBy(input, change);
        });
    }
    return state;
}

HydrostaticState surfaceState(double enclosedMassKilograms, double pressurePascals,
                              double potentialTemperatureKelvin) noexcept {
    // The reference density root moves towards higher densities for cold precursors.
    double lower = 1900.0;
    double upper = 3300.0;
    if (!(potentialTemperatureKelvin > 0.0 && enclosedMassKilograms > 0.0 && std::isfinite(enclosedMassKilograms) &&
          pressurePascals >= 0.0 && pressurePascals <= 1.0e8 &&
          evaluateMelt(lower, potentialTemperatureKelvin).pressurePascals < 0.0 &&
          evaluateMelt(upper, potentialTemperatureKelvin).pressurePascals > 0.0)) {
        return {};
    }
    for (unsigned iteration = 0; iteration < 52; ++iteration) {
        const double middle = std::midpoint(lower, upper);
        if (evaluateMelt(middle, potentialTemperatureKelvin).pressurePascals < 0.0) {
            lower = middle;
        } else {
            upper = middle;
        }
    }
    HydrostaticState state{enclosedMassKilograms, std::midpoint(lower, upper), potentialTemperatureKelvin};
    constexpr unsigned subdivisions = 8;
    for (unsigned index = 0; index < subdivisions; ++index) {
        state = advance(state, 0.0, pressurePascals / subdivisions, [](HydrostaticState input, double, double change) {
            return compressedBy(input, change);
        });
    }
    return state;
}

HydrostaticState descend(HydrostaticState state, double outerRadiusMeters, double innerRadiusMeters) noexcept {
    // The integration step controls quadrature only. It never limits the depth of a cell.
    constexpr double maximumStepMeters = 1000.0;
    const double distance = outerRadiusMeters - innerRadiusMeters;
    if (!(distance > 0.0 && innerRadiusMeters > 0.0 && state.densityKilogramsPerCubicMeter > 0.0 &&
          distance / maximumStepMeters < std::numeric_limits<unsigned>::max())) {
        return {};
    }
    const auto count = static_cast<unsigned>(std::ceil(distance / maximumStepMeters));
    const double step = -distance / count;
    for (unsigned index = 0; index < count; ++index) {
        state = advance(state, outerRadiusMeters + step * index, step, radialIncrement);
    }
    return state;
}

} // namespace derivean::simulation::interior
