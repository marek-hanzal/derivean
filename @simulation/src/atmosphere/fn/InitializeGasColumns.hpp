#pragma once

#include "atmosphere/schema/InitialAtmosphere.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cmath>
#include <numeric>

namespace derivean::simulation::atmosphere {

// Transfer the equilibrium solution to the polygons. Until a vertical profile
// exists, all gas above a polygon belongs to one column.
[[nodiscard]] inline bool initializeGasColumns(InitialAtmosphere& gas, const sphere::VoronoiSphereGrid& grid) {
    if (grid.cellAreasSquareMeters.size() != grid.totalCellCount || grid.totalCellCount == 0 ||
        !(grid.totalSurfaceAreaSquareMeters > 0.0) || !gas.columns.empty()) {
        return false;
    }
    const double mass = std::accumulate(gas.elements.begin(), gas.elements.end(), 0.0);
    const double molesPerPascal = mass / (gas.meanMolarMassKilogramsPerMole * gas.surfacePressurePascals);
    std::array<double, gasCount> totals{};
    gas.columns.reserve(grid.totalCellCount);
    for (double area : grid.cellAreasSquareMeters) {
        const double fraction = area / grid.totalSurfaceAreaSquareMeters;
        if (!(fraction > 0.0 && fraction <= 1.0)) {
            return false;
        }
        auto& column = gas.columns.emplace_back();
        for (std::size_t species = 0; species < gasCount; ++species) {
            column.gasMoles[species] = fraction * molesPerPascal * gas.partialPressuresPascals[species];
            totals[species] += column.gasMoles[species];
        }
    }
    for (std::size_t species = 0; species < gasCount; ++species) {
        const double target = molesPerPascal * gas.partialPressuresPascals[species];
        if (!std::isfinite(target) || !(std::abs(totals[species] - target) <= 1.0e-11 * target)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::atmosphere
