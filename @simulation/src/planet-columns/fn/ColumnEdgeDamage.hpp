#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::simulation::planetColumns {

// Evaluates geometric-mean pair damage across a Voronoi edge from its two endpoint cell brittleDamage values,
// clamped strictly to [0, maximumBrittleDamageValue]. Preserves cell-centered Lagrangian fault localization without
// storing a redundant per-edge array on PlanetColumns.
[[nodiscard]] inline double evaluatePairEdgeDamage(double firstCellBrittleDamage,
                                                   double secondCellBrittleDamage) noexcept {
    if (!(firstCellBrittleDamage > 0.0) || !(secondCellBrittleDamage > 0.0)) {
        return 0.0;
    }
    return std::clamp(std::sqrt(firstCellBrittleDamage * secondCellBrittleDamage), 0.0, maximumBrittleDamageValue);
}

[[nodiscard]] inline double evaluateColumnEdgeDamage(const PlanetColumns& columns, std::size_t edgeIndex) noexcept {
    if (!columns.grid || edgeIndex >= columns.grid->edges.size()) {
        return 0.0;
    }
    const auto& edge = columns.grid->edges[edgeIndex];
    if (edge.firstCellIndex >= columns.brittleDamage.size() || edge.secondCellIndex >= columns.brittleDamage.size()) {
        return 0.0;
    }
    return evaluatePairEdgeDamage(columns.brittleDamage[edge.firstCellIndex],
                                  columns.brittleDamage[edge.secondCellIndex]);
}

} // namespace derivean::simulation::planetColumns
