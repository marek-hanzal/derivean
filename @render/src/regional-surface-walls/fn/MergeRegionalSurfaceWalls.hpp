#pragma once

#include "regional-surface-geometry/schema/SampledSurfaceCell.hpp"
#include "regional-surface-walls/schema/SurfaceChunkContinuousGrid.hpp"

#include <array>
#include <glm/vec2.hpp>
#include <glm/vec4.hpp>
#include <vector>

namespace derivean::render::world {

struct SurfaceBorderSideDescriptor {
    unsigned sideBit = 0U;
    glm::ivec2 startVertex{};
    glm::ivec2 tangentDirection{};
    glm::ivec2 outwardDirection{};
    int insideStartIndex = 0;
    int insideStride = 0;
};

inline constexpr std::array<SurfaceBorderSideDescriptor, 4U> surfaceBorderSideDescriptors{{
    {engine::surfaceExplorer::westCoarseEdge,
     {0, 0},
     {0, 1},
     {-1, 0},
     0,
     static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide)},
    {engine::surfaceExplorer::eastCoarseEdge,
     {static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide),
      static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide)},
     {0, -1},
     {1, 0},
     static_cast<int>(
         engine::surfaceExplorer::cellsPerSurfaceChunkSide * engine::surfaceExplorer::cellsPerSurfaceChunkSide - 1U),
     -static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide)},
    {engine::surfaceExplorer::northCoarseEdge,
     {static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide), 0},
     {-1, 0},
     {0, -1},
     static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide - 1U),
     -1},
    {engine::surfaceExplorer::southCoarseEdge,
     {0, static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide)},
     {1, 0},
     {0, 1},
     static_cast<int>(engine::surfaceExplorer::cellsPerSurfaceChunkSide *
                      (engine::surfaceExplorer::cellsPerSurfaceChunkSide - 1U)),
     1},
}};

[[nodiscard]] int computeMaximumMergedWallCells(float chunkEdgeMeters, double planetRadiusMeters) noexcept;

void appendGreedyInteriorSurfaceWalls(std::vector<glm::vec4>& destination, glm::vec4 chunk,
                                      const SampledChunkCells& cells, double planetRadiusMeters,
                                      bool chunkHasSurfaceGaps = true,
                                      const SurfaceChunkContinuousGrid* continuousGrid = nullptr);

void appendGreedyBorderLineWalls(
    std::vector<glm::vec4>& destination, glm::vec4 chunk, const SurfaceBorderSideDescriptor& sideDescriptor,
    bool coarseNeighbor, const SampledChunkCells& cells,
    const std::array<SampledSurfaceCell, engine::surfaceExplorer::cellsPerSurfaceChunkSide>& neighborCells,
    double planetRadiusMeters, const SurfaceChunkContinuousGrid* continuousGrid = nullptr);

} // namespace derivean::render::world
