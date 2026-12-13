#include "terrain-publication/fn/PublishTerrain.hpp"

#include "fault-history/schema/FaultState.hpp"
#include "terrain-rift/fn/ResolveRift.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-material/schema/MaterialInventory.hpp"
#include "world-terrain/fn/BuildTerrain.hpp"

#include <algorithm>
#include <cstdint>
#include <utility>
#include <vector>

namespace derivean::simulation::planet {

bool publishTerrain(world::MaterialInventory& inventory, const FaultState& faults) {
    if (!inventory.grid) {
        return false;
    }
    const auto& grid = *inventory.grid;
    const auto& radii = grid.sphericalRadiiMeters;
    const auto& surface = inventory.surfaceDisplacementsMeters;
    const auto& base = inventory.basalDisplacementsMeters;
    const auto count = grid.totalCellCount;
    if (radii.size() < 3 || radii[radii.size() - 2] != grid.planetRadiusMeters || surface.size() != count ||
        base.size() != count || faults.markers.size() != count) {
        return false;
    }
    const double referenceThicknessMeters = grid.planetRadiusMeters - radii[radii.size() - 3];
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
            return false;
        }
        const double thicknessMeters = referenceThicknessMeters + (surface[cell] - base[cell]);
        const auto rift = resolveRift(marker, index, grid.planetRadiusMeters, thicknessMeters);
        if (!rift) {
            return false;
        }
        if (rift->halfLengthMeters != 0.) {
            rifts.push_back(*rift);
        }
    }
    const auto stationary = [](double displacementMeters) {
        return displacementMeters == 0.;
    };
    if (rifts.empty() && std::ranges::all_of(surface, stationary) && std::ranges::all_of(base, stationary)) {
        inventory.terrain.reset();
        return true;
    }
    auto terrain = world::buildTerrain(grid, surface, std::move(rifts));
    if (!terrain) {
        return false;
    }
    inventory.terrain = std::move(terrain);
    return true;
}

} // namespace derivean::simulation::planet
