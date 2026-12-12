#pragma once

#include "interior/schema/MantleShell.hpp"
#include "world-grid/schema/WorldGrid.hpp"
#include "world-volume/fn/SectorVolume.hpp"

#include <cstddef>

namespace derivean::simulation::interior {

[[nodiscard]] constexpr double radialCentroidMeters(double outer, double inner) noexcept {
    return 0.75 * (outer + inner) * (outer * outer + inner * inner) / (outer * outer + outer * inner + inner * inner);
}

[[nodiscard]] inline double cellVolumeCubicMeters(const MantleShell& shell, const world::WorldGrid& grid,
                                                  std::size_t cellIndex) noexcept {
    const double radius = grid.planetRadiusMeters;
    const double solidAngle = grid.cellAreasSquareMeters[cellIndex] / (radius * radius);
    return world::sectorVolumeCubicMeters(solidAngle, shell.innerRadiusMeters, shell.outerRadiusMeters);
}

} // namespace derivean::simulation::interior
