#include "surface-relief/fn/PrepareSurfaceRelief.hpp"

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "world-body/fn/Surface.hpp"

#include <utility>

namespace derivean::engine::surfaceExplorer {

std::shared_ptr<const SurfaceRelief> prepareSurfaceRelief(const world::MaterialInventory& inventory,
                                                          const std::shared_ptr<const SurfaceRelief>& previous) {
    const auto& grid = inventory.grid;
    if (!grid || !grid->totalCellCount || !world::validSurfaceDisplacements(inventory)) {
        return {};
    }
    const auto columnAt = [&](std::size_t cell) {
        return makeSurfaceVoxelColumn(world::surfaceDisplacementMeters(inventory, cell));
    };
    // Compare each top, including interior changes that leave both extrema unchanged.
    // Avoid allocating a new profile for sub-voxel changes on live pulses.
    if (previous && previous->planetaryCells && previous->planetaryCells->grid == grid &&
        hasValidPlanetarySurfaceRelief(*previous->planetaryCells)) {
        const auto& columns = previous->planetaryCells->cellColumns;
        std::size_t cell = 0;
        while (cell < columns.size() && columns[cell].topLayer == columnAt(cell).topLayer) {
            ++cell;
        }
        if (cell == columns.size()) {
            return previous;
        }
    }

    auto relief = buildPlanetarySurfaceRelief(grid);
    if (!inventory.surfaceDisplacementsMeters.empty()) {
        for (std::size_t cell = 0; cell < relief.cellColumns.size(); ++cell) {
            relief.cellColumns[cell] = columnAt(cell);
        }
        refreshPlanetarySurfaceReliefBounds(relief);
    }
    return std::make_shared<const SurfaceRelief>(
        SurfaceRelief{.planetaryCells = std::move(relief), .revision = previous ? previous->revision + 1 : 1});
}

} // namespace derivean::engine::surfaceExplorer
