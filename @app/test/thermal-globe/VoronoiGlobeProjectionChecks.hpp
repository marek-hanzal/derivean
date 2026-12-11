#pragma once

#include "math/fn/Vector3DoubleOperations.hpp"
#include "planet-surface-map/fn/BuildPlanetSurfaceMap.hpp"
#include "planet-surface-map/schema/PlanetSurfaceMap.hpp"
#include "planet/constant/PlanetConstants.hpp"
#include "sphere/constant/PlanetaryGridResolution.hpp"
#include "sphere/fn/BuildVoronoiSphereGrid.hpp"

#include <cmath>
#include <cstdio>

namespace derivean::application::test {

[[nodiscard]] inline bool verifyNativeCellAreas(const simulation::sphere::VoronoiSphereGrid& grid,
                                                const render::world::PlanetSurfaceMap& map, std::uint64_t revision) {
    if (map.grid.get() != &grid || map.worldRunIdentifier != 1U || map.snapshotRevision != revision ||
        map.visualRevision != revision || map.cellArea.values.size() != grid.totalCellCount ||
        map.cellArea.colors.size() != grid.totalCellCount) {
        return false;
    }
    for (std::size_t index = 0U; index < grid.totalCellCount; ++index) {
        // Use the physical polygon area as the oracle, independent of the display palette.
        const double squareMeters = map.cellArea.values[index] * 1'000'000.0;
        if (!(std::abs(squareMeters - grid.cellAreasSquareMeters[index]) <=
              1.0e-15 * grid.cellAreasSquareMeters[index])) {
            std::fprintf(stderr, "[voronoi-globe] cell %zu expected %.17g m², displayed %.17g m²\n", index,
                         grid.cellAreasSquareMeters[index], squareMeters);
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

[[nodiscard]] inline bool isDirectionInteriorToVoronoiCell(const simulation::sphere::VoronoiSphereGrid& grid,
                                                           const simulation::math::Vector3Double& direction,
                                                           std::uint32_t cellIndex) noexcept {
    const auto& center = grid.cellDirections[cellIndex];
    const std::uint8_t neighborCount = grid.cellPolygonVertexCounts[cellIndex];
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        const std::uint32_t edgeIndex = grid.cellIncidentEdgeIndices[cellIndex][slot];
        const auto& edge = grid.edges[edgeIndex];
        const std::uint32_t neighborIndex =
            edge.firstCellIndex == cellIndex ? edge.secondCellIndex : edge.firstCellIndex;
        const auto bisector = simulation::math::subtractVectors(center, grid.cellDirections[neighborIndex]);
        const double bisectorLength = simulation::math::computeVectorLength(bisector);
        if (bisectorLength <= 0.0) {
            continue;
        }
        const double signedSineDistance = simulation::math::computeDotProduct(direction, bisector) / bisectorLength;
        if (signedSineDistance < 2.0e-3) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::application::test
