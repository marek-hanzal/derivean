#pragma once
#include "world-material/schema/MaterialInventory.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {

struct TerrainColumn;

// With no basal field, move as few material boundaries as
// possible while sharing contraction over at least twice the displacement.
// The two ends of the spherical domain remain fixed.
[[nodiscard]] inline double faceDisplacementMeters(const WorldGrid& grid, double radius, double shift) {
    if (radius == grid.planetRadiusMeters) {
        return shift;
    }
    const double distance = std::abs(radius - grid.planetRadiusMeters);
    if (distance >= 2. * std::abs(shift)) {
        return 0.;
    }
    const double end = radius < grid.planetRadiusMeters ? grid.sphericalRadiiMeters.front() : grid.outerRadiusMeters;
    const double extent = std::min(2. * std::abs(shift), std::abs(end - grid.planetRadiusMeters));
    return distance >= extent ? 0. : shift * ((extent - distance) / extent);
}

// Index into a validated column field. The initial snapshot has no allocated shifts.
[[nodiscard]] inline double surfaceDisplacementMeters(const MaterialInventory& inventory, std::size_t column) noexcept {
    return inventory.surfaceDisplacementsMeters.empty() ? 0. : inventory.surfaceDisplacementsMeters[column];
}

[[nodiscard]] inline double basalDisplacementMeters(const MaterialInventory& inventory, std::size_t column) noexcept {
    return inventory.basalDisplacementsMeters.empty() ? 0. : inventory.basalDisplacementsMeters[column];
}

[[nodiscard]] double radialDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root,
                                              bool outer);
[[nodiscard]] bool validSurfaceDisplacements(const MaterialInventory& inventory);
[[nodiscard]] bool validColumnDisplacements(const MaterialInventory& inventory, std::size_t column);
[[nodiscard]] int surfaceSide(const WorldGrid& grid, const VolumeAddress& root);
[[nodiscard]] double surfaceDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root);
[[nodiscard]] double surfaceVolumeChangeCubicMeters(const MaterialInventory& inventory, const VolumeAddress& root);
// The radial overload resolves the mean column, including the displaced base.
[[nodiscard]] VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root, double radiusMeters);
[[nodiscard]] VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root,
                                           Vector3Double pointMeters);
// A depth probe already knows its exact height and samples the column once for both ownership and reporting.
[[nodiscard]] VolumeAddress terrainOwner(const WorldGrid& grid, VolumeAddress radialOwner, const TerrainColumn& column,
                                         double heightMeters);
} // namespace derivean::world
