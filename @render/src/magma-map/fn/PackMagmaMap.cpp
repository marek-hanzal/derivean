#include "magma-map/fn/PackMagmaMap.hpp"

#include "magma-map/fn/MagmaAppearance.hpp"
#include "planet-surface-map/fn/SelectPlanetSurfaceMapLayer.hpp"
#include "world-grid/fn/Panel.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <cmath>

namespace derivean::render::world {

std::vector<glm::vec4> packMagmaMap(const PlanetSurfaceMap& map) {
    if (!hasMagmaPaths(map) || map.grid->panelWidth > ::derivean::world::planetPanelWidth) {
        return {};
    }
    const std::size_t count = map.grid->totalCellCount;
    std::vector<const simulation::planet::MagmaPath*> selected(count);
    for (const auto& path : map.mantleFlow->magmaPaths) {
        if (path.cellIndex >= count || path.markerIndex >= count || path.transfer.delivered.mass < 0 ||
            path.transfer.extracted.mass < path.transfer.delivered.mass ||
            !(std::abs(computeVectorLengthSquared(path.direction) - 1.) <= ::derivean::world::projectionRoundoff) ||
            locateSurfaceCell(*map.grid, path.direction) != path.cellIndex) {
            return {};
        }
        auto& current = selected[path.cellIndex];
        if (!current || preferMagmaPath(path, *current)) {
            current = &path;
        }
    }

    // MagmaPaths.slang uses the first plane for column color and displaced geometry.
    // The second locates the actual opening trace, which can move away from its original cell.
    const double peak = maximumDeliveredMagmaKilograms(*map.mantleFlow);
    std::vector<glm::vec4> records(2 * count, glm::vec4(0.f));
    for (std::size_t cell = 0; cell < count; ++cell) {
        const auto height = static_cast<float>(map.surfaceHeight.values[cell]);
        if (!std::isfinite(height)) {
            return {};
        }
        const auto* path = selected[cell];
        records[cell] = glm::vec4(path ? magmaColor(*path, peak) : inactiveMagmaColor, height);
        if (path && path->transfer.extracted.mass > 0) {
            const auto& direction = path->direction;
            records[count + cell] = glm::vec4(direction.coordinateX, direction.coordinateY, direction.coordinateZ, 1.f);
        }
    }
    return records;
}

} // namespace derivean::render::world
