#include "world-layout/fn/MaterialWindow.hpp"
#include "world-body/fn/Surface.hpp"
#include <algorithm>
#include <cmath>

namespace derivean::world {

ContactWindow materialWindow(const MaterialInventory& inventory, const MetricCube& cube, VolumeAddress root) {
    const auto& grid = *inventory.grid;
    auto window = intersection::cellWindow(grid, cube, root);
    const double displacement = surfaceDisplacementMeters(inventory, root);
    if (displacement) {
        const auto axis = frameAxes(root.block)[2];
        const bool below = surfaceSide(grid, root) > 0;
        auto& boundary = below ? window.upper : window.lower;
        boundary = intersection::radialCut(grid, cube, axis, root.root[2] + (below ? 1. : 0.), displacement);
    }
    return window;
}

std::optional<std::vector<VoxelPart>> materialParts(const MaterialInventory& inventory, const MetricCube& cube,
                                                    std::span<const VoxelPart> reference) {
    const auto& grid = *inventory.grid;
    const double height = computeVectorLength(cube.centerMeters) - grid.planetRadiusMeters;
    const double reach = std::sqrt(3.) * .5 * cube.edgeMeters;
    std::map<VolumeAddress, double> columns;
    std::vector<VoxelPart> parts;
    for (const auto& part : reference) {
        const auto shift = surfaceDisplacementMeters(inventory, part.address);
        if (!shift || height + reach < std::min(0., shift) || height - reach > std::max(0., shift)) {
            parts.push_back(part);
            continue;
        }
        auto lower = part.address;
        if (surfaceSide(grid, lower) < 0) {
            --lower.root[2];
        }
        columns[lower] += part.volumeCubicMeters;
    }
    const double volume = cube.edgeMeters * cube.edgeMeters * cube.edgeMeters;
    const double roundoff = 256. * std::numeric_limits<double>::epsilon() * volume;
    for (const auto& [lower, expected] : columns) {
        double total = 0.;
        auto upper = lower;
        ++upper.root[2];
        for (const auto& root : {lower, upper}) {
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
