#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"
#include "world-volume/fn/SectorVolume.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

bool validWidths(const MaterialInventory& inventory) {
    const auto count = inventory.grid->totalCellCount;
    return (inventory.surfaceDisplacementsMeters.empty() || inventory.surfaceDisplacementsMeters.size() == count) &&
           (inventory.basalDisplacementsMeters.empty() || inventory.basalDisplacementsMeters.size() == count);
}

std::optional<std::size_t> surfaceFace(const MaterialInventory& inventory) {
    if (!inventory.grid || !validWidths(inventory)) {
        return {};
    }
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, grid.planetRadiusMeters);
    if (surface == radii.end() || std::next(surface) == radii.end() ||
        surface - radii.begin() < (inventory.basalDisplacementsMeters.empty() ? 1 : 2)) {
        return {};
    }
    return surface - radii.begin();
}

bool validColumn(const MaterialInventory& inventory, std::size_t surface, std::size_t column) {
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const double shift = surfaceDisplacementMeters(inventory, column);
    const double top = radii[surface] + shift;
    if (!inventory.basalDisplacementsMeters.empty()) {
        // Compare rounded world coordinates. Only these two faces may move.
        const double base = radii[surface - 1] + basalDisplacementMeters(inventory, column);
        return radii[surface - 2] < base && base < top && top < radii[surface + 1];
    }
    if (!(top > radii.front() && top < radii.back())) {
        return false;
    }
    // A single large displacement can contract several reference intervals.
    if (2. * std::abs(shift) >=
        std::min(grid.planetRadiusMeters - radii.front(), radii.back() - grid.planetRadiusMeters)) {
        double previous = radii.front();
        for (std::size_t index = 1; index < radii.size(); ++index) {
            const double current = radii[index] + faceDisplacementMeters(grid, radii[index], shift);
            if (!(current > previous)) {
                return false;
            }
            previous = current;
        }
    }
    return true;
}

std::optional<std::size_t> displacedColumn(const MaterialInventory& inventory, const VolumeAddress& root) {
    if ((inventory.surfaceDisplacementsMeters.empty() && inventory.basalDisplacementsMeters.empty()) ||
        !inventory.grid || !validWidths(inventory) || !surfaceSide(*inventory.grid, root)) {
        return {};
    }
    return surfaceIndex(inventory.grid->panelWidth, root.block, root.root[0], root.root[1]);
}

double displacementAtFace(const MaterialInventory& inventory, std::size_t column, std::size_t face) {
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const double shift = surfaceDisplacementMeters(inventory, column);
    if (inventory.basalDisplacementsMeters.empty()) {
        return faceDisplacementMeters(grid, radii[face], shift);
    }
    if (radii[face] == grid.planetRadiusMeters) {
        return shift;
    }
    return face + 1 < radii.size() && radii[face + 1] == grid.planetRadiusMeters
               ? basalDisplacementMeters(inventory, column)
               : 0.;
}

} // namespace

bool validSurfaceDisplacements(const MaterialInventory& inventory) {
    if (inventory.surfaceDisplacementsMeters.empty() && inventory.basalDisplacementsMeters.empty()) {
        return true;
    }
    const auto surface = surfaceFace(inventory);
    if (!surface) {
        return false;
    }
    for (std::size_t column = 0; column < inventory.grid->totalCellCount; ++column) {
        if (!validColumn(inventory, *surface, column)) {
            return false;
        }
    }
    return true;
}

bool validColumnDisplacements(const MaterialInventory& inventory, std::size_t column) {
    if (!inventory.grid || column >= inventory.grid->totalCellCount) {
        return false;
    }
    if (inventory.surfaceDisplacementsMeters.empty() && inventory.basalDisplacementsMeters.empty()) {
        return true;
    }
    const auto surface = surfaceFace(inventory);
    return surface && validColumn(inventory, *surface, column);
}

int surfaceSide(const WorldGrid& grid, const VolumeAddress& root) {
    if (root.block == centerBlock || root.root[2] < grid.transitionIntervals || root.horizontalLevel ||
        root.depthLevel || !validAddress(grid, root)) {
        return 0;
    }
    const auto interval = root.root[2] - grid.transitionIntervals;
    return grid.sphericalRadiiMeters[interval] < grid.planetRadiusMeters ? 1 : -1;
}

double surfaceDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root) {
    const auto column = displacedColumn(inventory, root);
    return column ? surfaceDisplacementMeters(inventory, *column) : 0.;
}

double radialDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root, bool outer) {
    const auto column = displacedColumn(inventory, root);
    return column ? displacementAtFace(inventory, *column, root.root[2] - inventory.grid->transitionIntervals + outer)
                  : 0.;
}

double surfaceVolumeChangeCubicMeters(const MaterialInventory& inventory, const VolumeAddress& root) {
    const auto column = displacedColumn(inventory, root);
    if (!column) {
        return 0.;
    }
    const auto& grid = *inventory.grid;
    const auto interval = root.root[2] - grid.transitionIntervals;
    const double innerShift = displacementAtFace(inventory, *column, interval);
    const double outerShift = displacementAtFace(inventory, *column, interval + 1);
    if (!innerShift && !outerShift) {
        return 0.;
    }
    const double inner = grid.sphericalRadiiMeters[interval];
    const double outer = grid.sphericalRadiiMeters[interval + 1];
    const double radius = grid.planetRadiusMeters;
    const double solidAngle = grid.cellAreasSquareMeters[*column] / (radius * radius);
    return integratedVolumeCubicMeters(solidAngle, outer, outer + outerShift, outerShift) -
           integratedVolumeCubicMeters(solidAngle, inner, inner + innerShift, innerShift);
}

VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root, double radiusMeters) {
    const auto column = displacedColumn(inventory, root);
    if (column && (surfaceDisplacementMeters(inventory, *column) || basalDisplacementMeters(inventory, *column))) {
        const auto& grid = *inventory.grid;
        const auto& radii = grid.sphericalRadiiMeters;
        const auto atOrAbove = [&](std::size_t index) {
            const double displacement = displacementAtFace(inventory, *column, index);
            // Stationary cuts keep the same rounding convention as sampleVolume.
            if (!displacement) {
                return radii[index] - radiusMeters <= projectionRoundoff * grid.outerRadiusMeters;
            }
            return radiusMeters >= radii[index] + displacement;
        };
        auto interval = root.root[2] - grid.transitionIntervals;
        while (interval && !atOrAbove(interval)) {
            --interval;
        }
        while (interval + 2 < radii.size() && atOrAbove(interval + 1)) {
            ++interval;
        }
        root.root[2] = interval + grid.transitionIntervals;
    }
    return root;
}

VolumeAddress terrainOwner(const WorldGrid& grid, VolumeAddress radialOwner, const TerrainColumn& column,
                           double heightMeters) {
    const auto side = surfaceSide(grid, radialOwner);
    if (!side) {
        return radialOwner;
    }
    // Only the two stocks sharing the reference surface exchange occupancy.
    // The entire gap belongs to the same exterior stock as the space above the roof.
    const auto face = radialOwner.root[2] - grid.transitionIntervals + (side > 0 ? 1u : 0u);
    const auto& radii = grid.sphericalRadiiMeters;
    if (face && face + 1 < radii.size() && radii[face] == grid.planetRadiusMeters) {
        const auto exterior = grid.transitionIntervals + face;
        radialOwner.root[2] = terrainContains(column, heightMeters) ? exterior - 1 : exterior;
    }
    return radialOwner;
}

VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root, Vector3Double pointMeters) {
    const double radiusMeters = computeVectorLength(pointMeters);
    const auto owner = displacedOwner(inventory, root, radiusMeters);
    if (!inventory.terrain || !inventory.grid || !(radiusMeters > 0.)) {
        return owner;
    }
    const auto direction = scaleVector(pointMeters, 1. / radiusMeters);
    return terrainOwner(*inventory.grid, owner, terrainColumn(*inventory.terrain, direction),
                        radiusMeters - inventory.grid->planetRadiusMeters);
}
} // namespace derivean::world
