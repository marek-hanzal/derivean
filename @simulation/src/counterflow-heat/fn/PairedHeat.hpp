#pragma once

#include "counterflow-heat/schema/HeatAllowance.hpp"
#include "mantle-exchange/fn/MixColumn.hpp"
#include "world-flux/schema/StockEdge.hpp"

#include <algorithm>
#include <cmath>
#include <span>

namespace derivean::simulation::planet::counterflow {

// Signed separation of the two depth intervals. A gradient that could
// vanish by swapping depths is not evidence of lateral numerical diffusion.
inline double separation(world::StockEdge lower, world::StockEdge upper, std::span<const HeatAllowance> stocks) {
    const auto left =
        std::minmax(stocks[lower.first].specificJoulesPerKilogram, stocks[upper.first].specificJoulesPerKilogram);
    const auto right =
        std::minmax(stocks[lower.second].specificJoulesPerKilogram, stocks[upper.second].specificJoulesPerKilogram);
    return std::max(0., right.first - left.second) - std::max(0., left.first - right.second);
}

// Match only net mass through the same wall. When both adjacent layers
// claim the same flow, prorate their shares against its single mass budget.
inline ColumnValues pairedHeat(std::size_t edge, std::size_t stride, std::span<const world::StockEdge> faces,
                               std::span<const world::QuantityCount> masses, std::span<const HeatAllowance> stocks) {
    ColumnValues kilograms{}, requested{}, joules{};
    std::array<double, mantleLayers - 1> matched{}, gradients{};
    for (std::size_t layer = 0; layer < matched.size(); ++layer) {
        const auto lower = edge + layer * stride;
        const auto upper = lower + stride;
        if (!masses[lower] || !masses[upper] || (masses[lower] > 0) == (masses[upper] > 0)) {
            continue;
        }
        gradients[layer] = separation(faces[lower], faces[upper], stocks);
        // Apportion every opposed mass before considering the thermal
        // contrast. An interval overlap in one pair must not release
        // its entire mass to a neighboring pair at first contact.
        kilograms[layer] = std::abs(world::massKilograms({.mass = masses[lower]}));
        kilograms[layer + 1] = std::abs(world::massKilograms({.mass = masses[upper]}));
        matched[layer] = std::min(kilograms[layer], kilograms[layer + 1]);
        requested[layer] += matched[layer];
        requested[layer + 1] += matched[layer];
    }
    for (std::size_t layer = 0; layer < matched.size(); ++layer) {
        if (gradients[layer] != 0.) {
            const double share =
                std::min({1., kilograms[layer] / requested[layer], kilograms[layer + 1] / requested[layer + 1]});
            const double correction = 0.5 * matched[layer] * share * gradients[layer];
            joules[layer] += correction;
            joules[layer + 1] += correction;
        }
    }
    return joules;
}

} // namespace derivean::simulation::planet::counterflow
