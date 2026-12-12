#pragma once

#include "atmosphere/fn/GasColumnMoles.hpp"
#include "world-grid/schema/WorldGrid.hpp"

namespace derivean::simulation::atmosphere {

// Transfer the equilibrium solution to the polygons. Until a vertical profile
// exists, all gas above a polygon belongs to one column.
[[nodiscard]] inline bool initializeGasColumns(InitialAtmosphere& gas, const world::WorldGrid& grid) {
    if (grid.cellAreasSquareMeters.size() != grid.totalCellCount || grid.totalCellCount == 0 ||
        !(grid.totalSurfaceAreaSquareMeters > 0.0) || !gas.columns.empty()) {
        return false;
    }
    const auto scale = molesPerPascal(gas);
    if (!scale) {
        return false;
    }
    gas.columns.reserve(grid.totalCellCount);
    for (double area : grid.cellAreasSquareMeters) {
        const double fraction = area / grid.totalSurfaceAreaSquareMeters;
        if (!(fraction > 0.0 && fraction <= 1.0)) {
            return false;
        }
        auto& column = gas.columns.emplace_back();
        for (std::size_t species = 0; species < gasCount; ++species) {
            column.gasMoles[species] = fraction * *scale * gas.partialPressuresPascals[species];
        }
    }
    return gasColumnMoles(gas).has_value();
}

} // namespace derivean::simulation::atmosphere
