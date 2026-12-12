#pragma once

#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "world-grid/fn/WorldGrid.hpp"
#include "world-vector/fn/Vector3DoubleOperations.hpp"

#include <array>
#include <cmath>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline auto buildGlobeTestGrid(std::uint32_t panelWidth = world::standardPanelWidth) {
    constexpr double radius = simulation::planet::planetReferenceRadiusMeters;
    constexpr std::array radii{0.5 * radius, radius, 1.01 * radius};
    return world::buildWorldGrid(panelWidth, radii, radius);
}

[[nodiscard]] inline bool verifyNativeCellAreas(const world::WorldGrid& grid,
                                                const render::world::PlanetSurfaceMap& map, std::uint64_t revision) {
    if (map.grid.get() != &grid || map.worldRunIdentifier != 1U || map.snapshotRevision != revision ||
        map.visualRevision != revision || map.cellArea.values.size() != grid.totalCellCount ||
        map.cellArea.colors.size() != grid.totalCellCount || map.volumeDepthMeters != 0.0 ||
        map.cellVolume.values.size() != grid.totalCellCount || map.cellVolume.colors.size() != grid.totalCellCount) {
        return false;
    }
    for (std::size_t index = 0U; index < grid.totalCellCount; ++index) {
        // Use the physical polygon area as the oracle, independent of the display palette.
        const double squareMeters = map.cellArea.values[index] * 1'000'000.0;
        if (!(std::abs(squareMeters - grid.cellAreasSquareMeters[index]) <=
              1.0e-15 * grid.cellAreasSquareMeters[index])) {
            std::fprintf(stderr, "[globe-storage] cell %zu expected %.17g m², displayed %.17g m²\n", index,
                         grid.cellAreasSquareMeters[index], squareMeters);
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool verifyOuterVolumeSlice(render::world::PlanetSurfaceMap& map) {
    const auto& grid = *map.grid;
    const double radius = grid.planetRadiusMeters;
    const double outer = grid.outerRadiusMeters;
    const double depth = (radius - outer) / 2.0;
    if (!render::world::setVolumeDepth(map, depth) || map.cellVolume.values.size() != grid.totalCellCount ||
        map.cellVolume.colors.size() != grid.totalCellCount) {
        return false;
    }
    const auto revision = map.visualRevision;
    if (render::world::setVolumeDepth(map, radius + 1.0) || render::world::setVolumeDepth(map, radius - outer - 1.0) ||
        map.volumeDepthMeters != depth || map.visualRevision != revision) {
        return false;
    }
    // A shell sector scales with the difference of cubed radii. Direct subtraction
    // loses about six bits for this 1% layer, allowing 1e-13 relative roundoff.
    const double effectiveThickness = (outer * outer * outer - radius * radius * radius) / (3.0 * radius * radius);
    for (std::size_t cell = 0; cell < grid.totalCellCount; ++cell) {
        const double expected = grid.cellAreasSquareMeters[cell] * effectiveThickness;
        const double displayed = map.cellVolume.values[cell];
        if (!(std::abs(displayed - expected) <= 1.0e-13 * expected)) {
            std::fprintf(stderr, "[globe-volume] cell %zu expected %.17g m³, displayed %.17g m³\n", cell, expected,
                         displayed);
            return false;
        }
    }
    return true;
}

inline void encodeGlobeCellIndices(render::world::PlanetSurfaceMap& map) {
    const std::size_t cellCount = map.grid->totalCellCount;
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        map.cellArea.colors[cellIndex] = glm::vec4{
            static_cast<float>(cellIndex & 0xFFU) / 255.0f,
            static_cast<float>((cellIndex >> 8U) & 0xFFU) / 255.0f,
            static_cast<float>((cellIndex >> 16U) & 0xFFU) / 255.0f,
            1.0f,
        };
    }
}

[[nodiscard]] inline bool isDirectionInsideSurfaceCell(const world::WorldGrid& grid,
                                                       const world::Vector3Double& direction,
                                                       std::uint32_t cellIndex) noexcept {
    const auto& corners = grid.cellPolygonCornerDirections[cellIndex];
    // Single-precision projection can round to either side at a cell edge.
    // Test against each physical boundary plane, independently of the lookup formula.
    constexpr double boundarySineTolerance = 1.0e-4;
    for (std::size_t corner = 0U; corner < corners.size(); ++corner) {
        const auto normal = world::computeCrossProduct(corners[corner], corners[(corner + 1U) % corners.size()]);
        if (std::abs(world::computeDotProduct(direction, normal)) <
            boundarySineTolerance * world::computeVectorLength(normal)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
