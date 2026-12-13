#pragma once

#include "world-body/fn/Surface.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>
#include <optional>

namespace derivean::engine {

// One click can afford clipping against every column independently. Intersect the
// ray with a solid sphere and four inward half-spaces for each column. The nearest
// entry can be a cap or a side exposed by its lower neighbour.
[[nodiscard]] inline std::optional<world::Vector3Double> intersectMaterialSurface(
    const world::MaterialInventory& inventory, world::Vector3Double originMeters, world::Vector3Double direction) {
    if (!inventory.grid || inventory.grid->cellPolygonCornerDirections.size() != inventory.grid->totalCellCount ||
        inventory.grid->cellDirections.size() != inventory.grid->totalCellCount ||
        (!inventory.surfaceDisplacementsMeters.empty() &&
         inventory.surfaceDisplacementsMeters.size() != inventory.grid->totalCellCount)) {
        return {};
    }
    const auto& grid = *inventory.grid;
    const auto ray = world::normalizeVector(direction);
    const double forward = -world::computeDotProduct(ray, originMeters);
    if (!(forward > 0.)) {
        return {};
    }
    const auto closest = world::addVectors(originMeters, world::scaleVector(ray, forward));
    const auto impactSquared = world::computeDotProduct(closest, closest);
    double nearest = std::numeric_limits<double>::infinity();
    std::optional<world::Vector3Double> result;
    for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const double radius = grid.planetRadiusMeters + world::surfaceDisplacementMeters(inventory, cell);
        const double discriminant = radius * radius - impactSquared;
        if (discriminant < 0.) {
            continue;
        }
        const double halfChord = std::sqrt(discriminant);
        double entry = std::max(0., forward - halfChord);
        double exit = std::min(nearest, forward + halfChord);
        const auto& corners = grid.cellPolygonCornerDirections[cell];
        for (std::size_t side = 0; side < corners.size() && entry < exit; ++side) {
            const auto inward = world::computeCrossProduct(corners[side], corners[(side + 1) % corners.size()]);
            const double start = world::computeDotProduct(inward, originMeters);
            const double rate = world::computeDotProduct(inward, ray);
            if (rate > 0.) {
                entry = std::max(entry, -start / rate);
            } else if (rate < 0.) {
                exit = std::min(exit, -start / rate);
            } else if (start < 0.) {
                exit = entry;
            }
        }
        if (entry >= exit) {
            continue;
        }
        auto hit = world::normalizeVector(world::addVectors(originMeters, world::scaleVector(ray, entry)));
        // A visible wall belongs to the higher column. Move the reported direction
        // inside that owner by a few projection roundoff bounds, below a voxel.
        if (world::locateSurfaceCell(grid, hit) != cell) {
            const double inwardFraction = 16. * world::projectionRoundoff * grid.panelWidth;
            hit = world::normalizeVector(
                world::addVectors(hit, world::scaleVector(grid.cellDirections[cell], inwardFraction)));
        }
        nearest = entry;
        result = hit;
    }
    return result;
}

} // namespace derivean::engine
