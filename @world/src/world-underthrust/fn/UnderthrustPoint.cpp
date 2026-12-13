#include "world-underthrust/fn/UnderthrustSection.hpp"

#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-interface-sector/fn/InterfaceSector.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain/fn/TerrainColumn.hpp"
#include "world-underthrust/fn/UnderthrustFloor.hpp"
#include "world-underthrust/fn/UnderthrustKey.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::world {
namespace {

std::optional<UnderthrustSpan> pointBounds(const MaterialInventory& inventory, const UnderthrustSection& section,
                                           double distance, Vector3Double position, double radius) noexcept {
    if (!inventory.terrain) {
        return underthrustSpan(section, distance);
    }
    const auto terrain = terrainColumn(*inventory.terrain, scaleVector(position, 1. / radius));
    const double reference = section.referenceRadiusMeters;
    const double height = radius - reference;
    if (!terrainContains(terrain, height) || insideUndercutLava(terrain, reference, height)) {
        return {};
    }
    const auto column = underthrustColumn(section, distance, terrain);
    if (!column) {
        return {};
    }
    // Only the two outside cuts use the marked body's cap tolerance.
    return UnderthrustSpan{column->outer.topRadiusMeters, column->inner.value_or(column->outer).bottomRadiusMeters};
}

} // namespace

const Underthrust* underthrustAtPoint(const MaterialInventory& inventory, Vector3Double positionMeters) noexcept {
    if (!inventory.grid || inventory.underthrusts.empty()) {
        return nullptr;
    }
    const auto& grid = *inventory.grid;
    const auto host = locateSurfaceCell(grid, positionMeters);
    const double radius = computeVectorLength(positionMeters);
    if (host >= grid.totalCellCount || !(radius > 0.) || !std::isfinite(radius)) {
        return nullptr;
    }
    const auto position = interfacePosition(grid, host, positionMeters);
    if (!position) {
        return nullptr;
    }
    const auto key = std::pair{host, position->side};
    const auto found = std::ranges::lower_bound(inventory.underthrusts, key, {}, underthrustKey);
    if (found == inventory.underthrusts.end() || underthrustKey(*found) != key) {
        return nullptr;
    }
    const auto section = underthrustSection(inventory, *found);
    if (!section) {
        return nullptr;
    }
    // A unit ray scaled by a planetary radius can round across the tip or either
    // cap. Resolve ties only when the two uncertainty bands are disjoint.
    const double uncertainty = projectionRoundoff * grid.outerRadiusMeters;
    double distance = position->coveredAreaSquareMeters / section->edgeLengthMeters;
    if (section->reachMeters > 2. * uncertainty && std::abs(distance - section->reachMeters) <= uncertainty) {
        distance = section->reachMeters;
    }
    const auto span = pointBounds(inventory, *section, distance, positionMeters, radius);
    if (!span) {
        return nullptr;
    }
    if (span->topRadiusMeters - span->bottomRadiusMeters > 2. * uncertainty) {
        if (std::abs(radius - span->topRadiusMeters) <= uncertainty) {
            return nullptr;
        }
        if (std::abs(radius - span->bottomRadiusMeters) <= uncertainty) {
            return &*found;
        }
    }
    return radius >= span->bottomRadiusMeters && radius < span->topRadiusMeters ? &*found : nullptr;
}

} // namespace derivean::world
