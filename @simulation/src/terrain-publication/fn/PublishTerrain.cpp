#include "terrain-publication/fn/PublishTerrain.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "lava-foundation/fn/LavaFoundation.hpp"
#include "terrain-rift/fn/ResolveRift.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain-index/fn/IndexRifts.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"
#include "world-terrain/fn/EquivalentHeight.hpp"
#include "world-terrain/fn/TerrainLimits.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {

std::optional<std::shared_ptr<const world::Terrain>> reconstructTerrain(const world::WorldGrid& grid,
                                                                        std::span<const double> surface,
                                                                        std::span<const double> base,
                                                                        const FaultState& faults,
                                                                        const LavaFoundation& foundation) {
    const auto& radii = grid.sphericalRadiiMeters;
    const auto count = grid.totalCellCount;
    if (radii.size() < 3 || radii[radii.size() - 2] != grid.planetRadiusMeters || surface.size() != count ||
        base.size() != count || faults.markers.size() != count) {
        return std::nullopt;
    }
    const double referenceThicknessMeters = grid.planetRadiusMeters - radii[radii.size() - 3];
    const auto availableBase = [&](std::uint32_t cell) {
        return world::equivalentHeightMeters(grid.planetRadiusMeters, base[cell] - referenceThicknessMeters);
    };
    std::vector<world::TerrainRift> rifts;
    for (std::uint32_t index = 0; index < count; ++index) {
        const auto& marker = faults.markers[index];
        if (!marker.response.fractured) {
            continue;
        }
        // The marker keeps its original index across cell and panel crossings.
        // Only its current host supplies the thickness of the upper stock.
        const auto cell = world::locateSurfaceCell(grid, marker.direction);
        if (cell >= count) {
            return std::nullopt;
        }
        const double thicknessMeters =
            world::equivalentHeightMeters(grid.planetRadiusMeters, surface[cell]) - availableBase(cell);
        const auto rift = resolveRift(marker, index, grid.planetRadiusMeters, thicknessMeters);
        if (!rift) {
            return std::nullopt;
        }
        if (rift->halfLengthMeters != 0.) {
            rifts.push_back(*rift);
        }
    }
    const auto stationary = [](double displacementMeters) {
        return displacementMeters == 0.;
    };
    if (rifts.empty() && foundation.deposits.empty() && std::ranges::all_of(surface, stationary) &&
        std::ranges::all_of(base, stationary)) {
        return std::shared_ptr<const world::Terrain>{};
    }
    auto terrain = std::make_shared<world::Terrain>();
    terrain->radiusMeters = grid.planetRadiusMeters;
    terrain->rifts = std::move(rifts);
    if (!world::indexRifts(*terrain, grid) || !projectLava(*terrain, grid, faults, foundation) ||
        !world::fitTerrainBed(*terrain, grid, surface)) {
        return std::nullopt;
    }
    // Check the final reconstruction, including neighbouring owners, bed
    // corrections and vertical throws. Reject before changing the inventory.
    const double outer = world::equivalentHeightMeters(grid.planetRadiusMeters, radii.back() - grid.planetRadiusMeters);
    for (std::uint32_t cell = 0; cell < count; ++cell) {
        const auto limits = world::terrainColumnLimits(*terrain, cell);
        if (!(limits.min >= availableBase(cell) && limits.max <= outer)) {
            return std::nullopt;
        }
    }
    return terrain;
}

bool publishTerrain(world::MaterialInventory& inventory, const FaultState& faults,
                    double densityKilogramsPerCubicMeter) {
    if (!inventory.grid) {
        return false;
    }
    auto terrain =
        reconstructTerrain(*inventory.grid, inventory.surfaceDisplacementsMeters, inventory.basalDisplacementsMeters,
                           faults, {inventory.magma.lava, densityKilogramsPerCubicMeter});
    if (!terrain) {
        return false;
    }
    inventory.terrain = std::move(*terrain);
    return true;
}

} // namespace derivean::simulation::planet
