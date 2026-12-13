#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-volume/fn/SectorVolume.hpp"
#include "world-volume/fn/Volume.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {

bool validSurfaceDisplacements(const MaterialInventory& inventory) {
    const auto& shifts = inventory.surfaceDisplacementsMeters;
    if (shifts.empty()) {
        return true;
    }
    if (!inventory.grid || shifts.size() != inventory.grid->totalCellCount) {
        return false;
    }
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto surface = std::ranges::find(radii, grid.planetRadiusMeters);
    if (surface == radii.begin() || surface == radii.end() || std::next(surface) == radii.end()) {
        return false;
    }
    const double lower = *std::prev(surface) - *surface;
    const double upper = *std::next(surface) - *surface;
    return std::ranges::all_of(shifts, [&](double shift) {
        return std::isfinite(shift) && lower < shift && shift < upper;
    });
}

int surfaceSide(const WorldGrid& grid, const VolumeAddress& root) {
    if (root.block == centerBlock || root.root[2] < grid.transitionIntervals || root.horizontalLevel ||
        root.depthLevel || !validAddress(grid, root)) {
        return 0;
    }
    const auto interval = root.root[2] - grid.transitionIntervals;
    if (grid.sphericalRadiiMeters[interval + 1] == grid.planetRadiusMeters) {
        return 1;
    }
    return grid.sphericalRadiiMeters[interval] == grid.planetRadiusMeters ? -1 : 0;
}

double surfaceDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root) {
    if (!inventory.grid || inventory.surfaceDisplacementsMeters.size() != inventory.grid->totalCellCount ||
        !surfaceSide(*inventory.grid, root)) {
        return 0.;
    }
    return inventory
        .surfaceDisplacementsMeters[surfaceIndex(inventory.grid->panelWidth, root.block, root.root[0], root.root[1])];
}

double surfaceVolumeChangeCubicMeters(const MaterialInventory& inventory, const VolumeAddress& root) {
    const double shift = surfaceDisplacementMeters(inventory, root);
    if (!shift) {
        return 0.;
    }
    const auto& grid = *inventory.grid;
    const auto index = surfaceIndex(grid.panelWidth, root.block, root.root[0], root.root[1]);
    const double radius = grid.planetRadiusMeters;
    const double solidAngle = grid.cellAreasSquareMeters[index] / (radius * radius);
    return surfaceSide(grid, root) * integratedVolumeCubicMeters(solidAngle, radius, radius + shift, shift);
}

VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root, double radiusMeters) {
    const double shift = surfaceDisplacementMeters(inventory, root);
    if (shift) {
        const int side = surfaceSide(*inventory.grid, root);
        const bool below = radiusMeters < inventory.grid->planetRadiusMeters + shift;
        if ((side > 0) != below) {
            root.root[2] += side;
        }
    }
    return root;
}
} // namespace derivean::world
