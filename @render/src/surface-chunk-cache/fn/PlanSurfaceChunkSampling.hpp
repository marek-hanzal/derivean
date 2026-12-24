#pragma once

#include "regional-surface-geometry/schema/SurfaceChunkSampling.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-relief/fn/LocateSurfaceReliefTriangle.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "surface-relief/schema/SingleDelaunayTriangleRegion.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <array>
#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

[[nodiscard]] glm::dvec3 computeSurfaceChartDirection(const engine::surfaceExplorer::SurfaceExplorer& explorer,
                                                      glm::dvec2 positionMeters, double radiusMeters) noexcept;

// Localized per-chunk surface-gap overlap check so planetary.hasSurfaceGaps only triggers 3D gap evaluation on chunks
// whose overlapping Delaunay triangle vertices actually carry an overhang or sea-ice keel cavity column.
[[nodiscard]] inline bool chunkMayHavePlanetarySurfaceGaps(
    glm::vec4 chunk, const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters, std::uint32_t& hintTriangleIndex,
    const engine::surfaceExplorer::SingleDelaunayTriangleRegion* singleTriangle = nullptr) noexcept {
    if (!planetary.hasSurfaceGaps) {
        return false;
    }
    if (planetary.grid == nullptr || planetary.cellColumns.empty()) {
        return true;
    }
    const auto columnHasGap = [&](std::uint32_t cellIndex) noexcept -> bool {
        return cellIndex < planetary.cellColumns.size() &&
               engine::surfaceExplorer::hasSurfaceGap(planetary.cellColumns[cellIndex]);
    };
    if (singleTriangle != nullptr && singleTriangle->valid) {
        return columnHasGap(singleTriangle->nearestCellIndex) || columnHasGap(singleTriangle->vertexCellIndices[0U]) ||
               columnHasGap(singleTriangle->vertexCellIndices[1U]) ||
               columnHasGap(singleTriangle->vertexCellIndices[2U]);
    }
    const double spacingMeters =
        static_cast<double>(chunk.z) / static_cast<double>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    const double borderPaddingMeters = 2.0 * spacingMeters;
    const double minimumEastMeters = static_cast<double>(chunk.x) - borderPaddingMeters;
    const double minimumSouthMeters = static_cast<double>(chunk.y) - borderPaddingMeters;
    const double maximumEastMeters = static_cast<double>(chunk.x) + static_cast<double>(chunk.z) + borderPaddingMeters;
    const double maximumSouthMeters = static_cast<double>(chunk.y) + static_cast<double>(chunk.z) + borderPaddingMeters;
    const std::array<glm::dvec2, 5U> probeCharts{{
        {minimumEastMeters, minimumSouthMeters},
        {maximumEastMeters, minimumSouthMeters},
        {minimumEastMeters, maximumSouthMeters},
        {maximumEastMeters, maximumSouthMeters},
        {static_cast<double>(chunk.x) + 0.5 * static_cast<double>(chunk.z),
         static_cast<double>(chunk.y) + 0.5 * static_cast<double>(chunk.z)},
    }};
    for (const glm::dvec2 probeChart : probeCharts) {
        const glm::dvec3 direction = computeSurfaceChartDirection(explorer, probeChart, radiusMeters);
        const auto located = engine::surfaceExplorer::locatePlanetaryDelaunayTriangleWithHint(planetary, direction,
                                                                                              hintTriangleIndex, true);
        if (columnHasGap(located.nearestCellIndex) || columnHasGap(located.vertexCellIndices[0U]) ||
            columnHasGap(located.vertexCellIndices[1U]) || columnHasGap(located.vertexCellIndices[2U])) {
            return true;
        }
    }
    return false;
}

[[nodiscard]] SurfaceChunkSampling planSurfaceChunkSampling(
    glm::vec4 chunk, const engine::surfaceExplorer::SurfaceRelief& relief,
    const engine::surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const engine::surfaceExplorer::SurfaceExplorer& explorer, double radiusMeters,
    bool ignoreLocalFlow = false) noexcept;

} // namespace derivean::render::world
