#pragma once

#include "interior/schema/MantleShell.hpp"
#include "sphere/schema/VoronoiSphereGrid.hpp"

#include <cstddef>

namespace derivean::simulation::interior {

// Integrate r² dr over a spherical sector. Factor the difference of cubes
// to retain precision for thin layers.
[[nodiscard]] constexpr double volumePerSteradian(double outer, double inner) noexcept {
    return (outer - inner) * (outer * outer + outer * inner + inner * inner) / 3.0;
}

[[nodiscard]] constexpr double radialCentroidMeters(double outer, double inner) noexcept {
    return 0.75 * (outer + inner) * (outer * outer + inner * inner) / (outer * outer + outer * inner + inner * inner);
}

[[nodiscard]] inline double cellVolumeCubicMeters(const MantleShell& shell, const sphere::VoronoiSphereGrid& grid,
                                                  std::size_t cellIndex) noexcept {
    const double radius = grid.planetRadiusMeters;
    return grid.cellAreasSquareMeters[cellIndex] / (radius * radius) *
           volumePerSteradian(shell.outerRadiusMeters, shell.innerRadiusMeters);
}

// A radial face is shared by the same polygon on adjacent shells.
// A lateral face is shared by the two columns of the original Voronoi edge.
[[nodiscard]] inline double radialFaceAreaSquareMeters(const sphere::VoronoiSphereGrid& grid, std::size_t cellIndex,
                                                       double radiusMeters) noexcept {
    const double ratio = radiusMeters / grid.planetRadiusMeters;
    return grid.cellAreasSquareMeters[cellIndex] * ratio * ratio;
}

[[nodiscard]] inline double lateralFaceAreaSquareMeters(const MantleShell& shell, const sphere::VoronoiSphereGrid& grid,
                                                        std::size_t edgeIndex) noexcept {
    return grid.edges[edgeIndex].edgeLengthMeters / grid.planetRadiusMeters *
           (shell.outerRadiusMeters - shell.innerRadiusMeters) * (shell.outerRadiusMeters + shell.innerRadiusMeters) *
           0.5;
}

} // namespace derivean::simulation::interior
