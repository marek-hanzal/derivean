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
    for (double shift : shifts) {
        if (!std::isfinite(shift) || !(*surface + shift > radii.front() && *surface + shift < radii.back())) {
            return false;
        }
        // Reject faces that would coincide after rounding to world coordinates.
        if (2. * std::abs(shift) >= std::min(*surface - radii.front(), radii.back() - *surface)) {
            double previous = radii.front();
            for (std::size_t index = 1; index < radii.size(); ++index) {
                const double current = radii[index] + faceDisplacementMeters(grid, radii[index], shift);
                if (!(current > previous)) {
                    return false;
                }
                previous = current;
            }
        }
    }
    return true;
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
    if (!inventory.grid || inventory.surfaceDisplacementsMeters.size() != inventory.grid->totalCellCount ||
        !surfaceSide(*inventory.grid, root)) {
        return 0.;
    }
    return inventory
        .surfaceDisplacementsMeters[surfaceIndex(inventory.grid->panelWidth, root.block, root.root[0], root.root[1])];
}

double radialDisplacementMeters(const MaterialInventory& inventory, const VolumeAddress& root, bool outer) {
    const double shift = surfaceDisplacementMeters(inventory, root);
    if (!shift) {
        return 0.;
    }
    const auto& grid = *inventory.grid;
    return faceDisplacementMeters(grid, grid.sphericalRadiiMeters[root.root[2] - grid.transitionIntervals + outer],
                                  shift);
}

double surfaceVolumeChangeCubicMeters(const MaterialInventory& inventory, const VolumeAddress& root) {
    const double shift = surfaceDisplacementMeters(inventory, root);
    if (!shift) {
        return 0.;
    }
    const auto& grid = *inventory.grid;
    const auto interval = root.root[2] - grid.transitionIntervals;
    const double inner = grid.sphericalRadiiMeters[interval];
    const double outer = grid.sphericalRadiiMeters[interval + 1];
    const double innerShift = faceDisplacementMeters(grid, inner, shift);
    const double outerShift = faceDisplacementMeters(grid, outer, shift);
    if (!innerShift && !outerShift) {
        return 0.;
    }
    const auto index = surfaceIndex(grid.panelWidth, root.block, root.root[0], root.root[1]);
    const double radius = grid.planetRadiusMeters;
    const double solidAngle = grid.cellAreasSquareMeters[index] / (radius * radius);
    return integratedVolumeCubicMeters(solidAngle, outer, outer + outerShift, outerShift) -
           integratedVolumeCubicMeters(solidAngle, inner, inner + innerShift, innerShift);
}

VolumeAddress displacedOwner(const MaterialInventory& inventory, VolumeAddress root, double radiusMeters) {
    const double shift = surfaceDisplacementMeters(inventory, root);
    if (shift) {
        const auto& grid = *inventory.grid;
        const auto& radii = grid.sphericalRadiiMeters;
        const auto atOrAbove = [&](std::size_t index) {
            const double displacement = faceDisplacementMeters(grid, radii[index], shift);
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
} // namespace derivean::world
