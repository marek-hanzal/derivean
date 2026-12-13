#include "world-layout/fn/MaterialWindow.hpp"
#include "world-body/fn/Surface.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {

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
    const double reach = std::sqrt(3.) * .5 * cube.edgeMeters;
    std::map<VolumeAddress, double> columns;
    std::vector<VoxelPart> parts;
    for (const auto& part : reference) {
        const auto shift = surfaceDisplacementMeters(inventory, part.address);
        if (!shift || std::abs(radius - grid.planetRadiusMeters) > 3. * std::abs(shift) + reach) {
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
