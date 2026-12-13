#include "world-layout/fn/MaterialWindow.hpp"
#include "world-body/fn/Surface.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

// Every reference fragment of one column must make the same clipping decision,
// including a fragment whose own faces did not move.
bool intersectsSweep(const MaterialInventory& inventory, std::size_t column, double radius, double reach) {
    const auto& grid = *inventory.grid;
    const double height = surfaceDisplacementMeters(inventory, column);
    if (inventory.basalDisplacementsMeters.empty()) {
        // The shared contraction extends two displacements from the surface.
        return height && std::abs(radius - grid.planetRadiusMeters) <= 3. * std::abs(height) + reach;
    }
    const auto crosses = [&](double reference, double shift) {
        const double current = reference + shift;
        return shift && radius - reach <= std::max(reference, current) &&
               radius + reach >= std::min(reference, current);
    };
    if (crosses(grid.planetRadiusMeters, height)) {
        return true;
    }
    // A validated basal field always has a spherical neighbour below the surface.
    const auto surface = std::ranges::find(grid.sphericalRadiiMeters, grid.planetRadiusMeters);
    return crosses(*std::prev(surface), basalDisplacementMeters(inventory, column));
}

} // namespace

ContactWindow materialWindow(const MaterialInventory& inventory, const MetricCube& cube, VolumeAddress root) {
    const auto& grid = *inventory.grid;
    auto window = intersection::cellWindow(grid, cube, root);
    for (bool outer : {false, true}) {
        const double displacement = radialDisplacementMeters(inventory, root, outer);
        if (displacement) {
            auto& boundary = outer ? window.upper : window.lower;
            boundary =
                intersection::radialCut(grid, cube, frameAxes(root.block)[2], root.root[2] + outer, displacement);
        }
    }
    return window;
}

std::optional<std::vector<VoxelPart>> materialParts(const MaterialInventory& inventory, const MetricCube& cube,
                                                    std::span<const VoxelPart> reference) {
    const auto& grid = *inventory.grid;
    const double radius = computeVectorLength(cube.centerMeters);
    const double padding =
        inventory.basalDisplacementsMeters.empty() ? 0. : projectionRoundoff * grid.outerRadiusMeters;
    const double reach = std::sqrt(3.) * .5 * cube.edgeMeters + padding;
    std::map<VolumeAddress, double> columns;
    std::vector<VoxelPart> parts;
    for (const auto& part : reference) {
        const auto& root = part.address;
        if (!surfaceSide(grid, root)) {
            parts.push_back(part);
            continue;
        }
        const auto index = surfaceIndex(grid.panelWidth, root.block, root.root[0], root.root[1]);
        if (!validColumnDisplacements(inventory, index)) {
            return {};
        }
        if (!intersectsSweep(inventory, index, radius, reach)) {
            parts.push_back(part);
            continue;
        }
        auto column = part.address;
        column.root[2] = grid.transitionIntervals;
        columns[column] += part.volumeCubicMeters;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const double roundoff = 256. * std::numeric_limits<double>::epsilon() * volume;
    for (const auto& [column, expected] : columns) {
        double total = 0.;
        auto root = displacedOwner(inventory, column, radius - reach);
        const auto last = displacedOwner(inventory, root, radius + reach);
        // Angular limits and both fixed endpoints are unchanged. If this whole
        // column fragment has one owner, its measured volume is unchanged.
        if (root == last && !inventory.basalDisplacementsMeters.empty()) {
            parts.push_back({root, expected});
            continue;
        }
        for (; root.root[2] <= last.root[2]; ++root.root[2]) {
            const auto window = materialWindow(inventory, cube, root);
            // No lower cap means the whole probe is below this interval.
            // A zero upper cap means the whole probe lies above it.
            if (!window.lower || (window.upper && !window.upper->sphereMeters && !window.upper->planeMeters)) {
                continue;
            }
            const double amount = intersection::windowVolume(window, cube);
            if (!(amount >= -roundoff && std::isfinite(amount))) {
                return {};
            }
            if (amount > roundoff) {
                parts.push_back({root, amount});
                total += amount;
            }
        }
        if (std::abs(total - expected) > 1.e-9 * volume) {
            return {};
        }
    }
    std::ranges::sort(parts, {}, &VoxelPart::address);
    return parts;
}
} // namespace derivean::world
