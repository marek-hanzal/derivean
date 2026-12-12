#include "mantle-flow/fn/Flow.hpp"

#include "convection/fn/FaceTransport.hpp"
#include "interior/fn/ShellGeometry.hpp"

#include <algorithm>
#include <cmath>
#include <numeric>

namespace derivean::simulation::mantle {
namespace {

// Incoming formulation uses continuity. A signed resolved stream carries
// its donor, while the unresolved overturn adds equal flow both ways.
void assemble(FlowState& state, double seconds) {
    auto& matrix = state.levels.front();
    const auto depths = matrix.depths;
    for (std::size_t row = 0; row < state.mass.size(); ++row) {
        matrix.storage[row] = state.mass[row] / seconds;
        if ((row + 1) % depths != 0) {
            matrix.below[row] = state.exchange[row] + std::max(0.0, state.outward[row]);
            matrix.above[row + 1] = state.exchange[row] + std::max(0.0, -state.outward[row]);
        }
    }
    for (std::size_t side = 0; side < matrix.sides.size(); side += 2) {
        for (std::size_t depth = 0; depth < depths; ++depth) {
            const double flow = state.lateral[side / 2 * depths + depth];
            matrix.incoming[side * depths + depth] = std::max(0.0, -flow);
            matrix.incoming[(side + 1) * depths + depth] = std::max(0.0, flow);
        }
    }
}

bool moveScalar(FlowState& state, Field& quantity) {
    const auto& storage = state.levels.front().storage;
    const auto [low, high] = std::minmax_element(quantity.begin(), quantity.end());
    const double minimum = *low, maximum = *high;
    if (minimum == maximum) {
        return true;
    }
    Field load(quantity.size());
    const double totalMass = std::accumulate(state.mass.begin(), state.mass.end(), 0.0);
    const double mean = std::inner_product(quantity.begin(), quantity.end(), state.mass.begin(), 0.0) / totalMass;
    // The closed transport operator annihilates constants. Solve only the
    // deviations and enforce their prescribed mass integral separately:
    // a tiny relative error in a very stiff row can dominate its storage.
    double requested = 0.0;
    for (std::size_t row = 0; row < load.size(); ++row) {
        quantity[row] -= mean;
        requested += state.mass[row] * quantity[row];
        load[row] = storage[row] * quantity[row];
    }
    if (!solveTransport(state.levels, load, quantity, state.progress)) {
        return false;
    }
    const double solved = std::inner_product(quantity.begin(), quantity.end(), state.mass.begin(), 0.0);
    const double shift = (requested - solved) / totalMass;
    const double resolution = std::max(std::abs(minimum), std::abs(maximum));
    // Reject a failed solve before imposing the invariant. For a solution
    // touching a bound, restrict residual redistribution to unused capacity.
    constexpr double relativeResolution = 1e-8;
    if (!(std::abs(shift) <= relativeResolution * resolution)) {
        return false;
    }
    double excess = 0;
    for (std::size_t row = 0; row < load.size(); ++row) {
        auto& value = quantity[row];
        value += mean + shift;
        const double bounded = std::clamp(value, minimum, maximum);
        if (!(std::abs(bounded - value) <= relativeResolution * resolution)) {
            return false;
        }
        excess += (value - bounded) * state.mass[row];
        value = bounded;
    }
    if (excess != 0.0) {
        const double bound = excess > 0.0 ? maximum : minimum;
        const double capacity = totalMass * (bound - mean) + excess - requested;
        if (!(capacity != 0.0 && excess / capacity >= 0 && excess / capacity <= 1)) {
            return false;
        }
        for (auto& value : quantity) {
            value = std::lerp(value, bound, excess / capacity);
        }
    }
    return true;
}

} // namespace

bool transport(FlowState& state, magma::MagmaOcean& ocean, double seconds) {
    const auto depths = ocean.layers.size();
    assemble(state, seconds);
    if (!factor(state.levels, false)) {
        return false;
    }
    Field predicted = state.specificEnthalpy;
    if (!moveScalar(state, predicted)) {
        return false;
    }
    // A neighbouring overturn can destabilize a neutral interface within
    // this interval. Solve again from the same inventory before any deposit.
    bool added = false;
    for (std::size_t depth = 0; depth + 1 < depths; ++depth) {
        const auto& face = state.interfaces[depth];
        const auto& shell = ocean.layers[depth].shell;
        const double ratio = shell.innerRadiusMeters * shell.innerRadiusMeters /
                             (interior::volumePerSteradian(shell.outerRadiusMeters, shell.innerRadiusMeters) *
                              shell.referenceDensityKilogramsPerCubicMeter);
        for (std::size_t row = depth; row < state.mass.size(); row += depths) {
            if (state.exchange[row] == 0.0 && predicted[row + 1] > predicted[row]) {
                const double amount =
                    convection::exchangePerSquareMeterPerSecond(face, ocean.referencePotentialTemperatureKelvin,
                                                                predicted[row], predicted[row + 1]) *
                    ratio * state.mass[row];
                if (!(amount >= 0 && std::isfinite(amount))) {
                    return false;
                }
                if (amount > 0) {
                    state.exchange[row] = amount;
                    added = true;
                }
            }
        }
    }
    if (added) {
        assemble(state, seconds);
        predicted = state.specificEnthalpy;
        if (!factor(state.levels, false) || !moveScalar(state, predicted)) {
            return false;
        }
    }
    state.specificEnthalpy.swap(predicted);
    for (const auto element : state.tracers) {
        for (std::size_t row = 0; row < state.mass.size(); ++row) {
            predicted[row] = ocean.layers[row % depths].portions[row / depths].elements[element] / state.mass[row];
        }
        if (!moveScalar(state, predicted)) {
            return false;
        }
        for (std::size_t row = 0; row < state.mass.size(); ++row) {
            ocean.layers[row % depths].portions[row / depths].elements[element] = state.mass[row] * predicted[row];
        }
    }
    for (std::size_t row = 0; row < state.mass.size(); ++row) {
        ocean.layers[row % depths].portions[row / depths].enthalpyJoules =
            state.mass[row] * state.specificEnthalpy[row];
    }
    return true;
}

} // namespace derivean::simulation::mantle
