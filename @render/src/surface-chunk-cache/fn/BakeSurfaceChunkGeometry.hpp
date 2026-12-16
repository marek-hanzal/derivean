#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/fn/MergeRegionalSurfaceWalls.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"
#include "regional-surface-walls/schema/WallExternalCornerElevation.hpp"
#include "surface-chunk-cache/schema/CachedSurfaceChunkGeometry.hpp"
#include "surface-chunk-cache/schema/SurfaceChunkBorderLine.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"

#include <array>
#include <cstddef>
#include <glm/vec4.hpp>
#include <span>

namespace derivean::render::world {

[[nodiscard]] bool surfaceBorderSideIsOwned(unsigned edgeFlags, unsigned sideBit) noexcept;

template <typename SampleNeighbor>
[[nodiscard]] std::array<SurfaceChunkBorderLine, 4U> populateOwnedSurfaceBorderLines(
    unsigned edgeFlags, bool skipCoarseNeighbors, const SampleNeighbor& sampleNeighbor) {
    constexpr int cellsPerSide = static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide);
    std::array<SurfaceChunkBorderLine, 4U> borderLines{};
    for (std::size_t sideIndex = 0U; sideIndex < surfaceBorderSideDescriptors.size(); ++sideIndex) {
        const auto& descriptor = surfaceBorderSideDescriptors[sideIndex];
        const bool coarseNeighbor = (edgeFlags & descriptor.sideBit) != 0U;
        if (!surfaceBorderSideIsOwned(edgeFlags, descriptor.sideBit) || (coarseNeighbor && skipCoarseNeighbors)) {
            continue;
        }
        auto& line = borderLines[sideIndex];
        line.owned = true;
        line.coarseNeighbor = coarseNeighbor;
        const int width = line.coarseNeighbor ? 2 : 1;
        for (int offset = 0; offset < cellsPerSide; offset += width) {
            const SampledSurfaceCell neighbor = sampleNeighbor(descriptor, offset, width);
            for (int segment = 0; segment < width; ++segment) {
                line.neighborCells[static_cast<std::size_t>(offset) + static_cast<std::size_t>(segment)] = neighbor;
            }
        }
    }
    return borderLines;
}

void updateEstimatedSurfaceChunkBytes(CachedSurfaceChunkGeometry& output) noexcept;

void bakeUniformSurfaceChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, const SampledSurfaceCell& cell);

void bakeSampledSurfaceChunk(CachedSurfaceChunkGeometry& output, glm::vec4 chunk, const SampledChunkCells& cells,
                             const std::array<SurfaceChunkBorderLine, 4U>& borderLines, double planetRadiusMeters,
                             std::span<const WallExternalCornerElevation> extraCornerElevations = {},
                             const SurfaceChunkContinuousGrid* continuousGrid = nullptr);

} // namespace derivean::render::world
