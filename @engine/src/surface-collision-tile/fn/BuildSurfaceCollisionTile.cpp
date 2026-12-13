#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>

#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>
#include <stdexcept>

namespace derivean::engine::surfaceExplorer {

namespace {

constexpr int width = static_cast<int>(cellsPerSurfaceChunkSide);
constexpr float cellMeters = 1.0f / static_cast<float>(surfaceCellsPerMeter);
using TileColumns = std::array<std::array<SurfaceVoxelColumn, width + 2>, width + 2>;

[[nodiscard]] std::optional<SurfaceVoxelColumn> findUniformCoarseColumn(const SurfaceExplorer& explorer,
                                                                        const PlanetarySurfaceRelief& planetary,
                                                                        double radiusMeters, glm::ivec2 minimumCell) {
    // Detailed terrain can change inside a single planetary cell, even under a level roof.
    if (planetary.terrain) {
        return std::nullopt;
    }
    if (planetary.isUniformElevation) {
        return planetary.cellColumns.front();
    }
    const auto worldCorner = [&](int east, int south) {
        const auto chart = glm::dvec2(minimumCell + glm::ivec2{east, south}) / (radiusMeters * surfaceCellsPerMeter);
        return glm::normalize(surfaceDirectionToWorld(explorer, {chart.x, 1.0, chart.y}));
    };
    const std::array corners{worldCorner(-1, -1), worldCorner(width + 1, -1), worldCorner(-1, width + 1),
                             worldCorner(width + 1, width + 1)};
    const auto cellAt = [&](glm::dvec3 direction) {
        return ::derivean::world::locateSurfaceCell(*planetary.grid, {direction.x, direction.y, direction.z});
    };
    const std::uint32_t firstCell = cellAt(corners.front());
    if (firstCell >= planetary.cellColumns.size()) {
        return std::nullopt;
    }
    // A cubed-sphere cell is convex (an intersection of half-spaces through the sphere center).
    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        if (cellAt(corners[cornerIndex]) != firstCell) {
            return std::nullopt;
        }
    }
    return planetary.cellColumns[firstCell];
}

[[nodiscard]] std::optional<SurfaceVoxelColumn> readTileColumns(const SurfaceExplorer& explorer,
                                                                const SurfaceRelief* relief, double radiusMeters,
                                                                glm::ivec2 minimumCell, TileColumns& columns) {
    if (!relief) {
        return SurfaceVoxelColumn{};
    }
    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        return relief->reference;
    }
    const auto& planetary = *relief->planetaryCells;
    if (const auto uniform = findUniformCoarseColumn(explorer, planetary, radiusMeters, minimumCell)) {
        return uniform;
    }

    bool uniform = true;
    for (int south = -1; south <= width; ++south) {
        for (int east = -1; east <= width; ++east) {
            const auto center = readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{east, south}) / radiusMeters;
            const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
            auto& column = columns[south + 1][east + 1];
            column = readPlanetarySurfaceVoxelColumn(planetary, direction);
            uniform = uniform && column == columns.front().front();
        }
    }
    if (uniform) {
        return columns.front().front();
    }
    return std::nullopt;
}

[[nodiscard]] float layerHeightMeters(std::int32_t layer) noexcept {
    return static_cast<float>(layer * surfaceVoxelHeightMeters);
}

void appendQuad(JPH::TriangleList& triangles, JPH::Float3 first, JPH::Float3 second, JPH::Float3 third,
                JPH::Float3 fourth) {
    triangles.emplace_back(first, second, third);
    triangles.emplace_back(first, third, fourth);
}

void appendHorizontalFaces(JPH::TriangleList& triangles, const SurfaceVoxelColumn& column, float west, float north,
                           float east, float south) {
    const auto appendUpward = [&](std::int32_t layer) {
        const float height = layerHeightMeters(layer);
        appendQuad(triangles, {west, height, north}, {west, height, south}, {east, height, south},
                   {east, height, north});
    };
    appendUpward(column.topLayer);
    if (hasSurfaceGap(column)) {
        appendUpward(column.floorLayer);
        // Jolt MeshShape triangles face the empty space, so the underside winds in reverse.
        const float ceiling = layerHeightMeters(column.ceilingLayer);
        appendQuad(triangles, {west, ceiling, north}, {east, ceiling, north}, {east, ceiling, south},
                   {west, ceiling, south});
    }
}

void appendExposedWalls(JPH::TriangleList& triangles, const SurfaceVoxelColumn& inside,
                        const SurfaceVoxelColumn& outside, glm::vec2 start, glm::vec2 end) {
    forEachExposedSurfaceWall(inside, outside, [&](std::int32_t bottomLayer, std::int32_t topLayer) {
        const float bottom = layerHeightMeters(bottomLayer);
        const float top = layerHeightMeters(topLayer);
        appendQuad(triangles, {start.x, bottom, start.y}, {end.x, bottom, end.y}, {end.x, top, end.y},
                   {start.x, top, start.y});
    });
}

void appendMixedTile(JPH::TriangleList& triangles, const TileColumns& columns) {
    triangles.reserve(2 * (width + 2) * (width + 2));
    for (int south = -1; south <= width; ++south) {
        for (int east = -1; east <= width; ++east) {
            const float westEdge = static_cast<float>(east) * cellMeters;
            const float northEdge = static_cast<float>(south) * cellMeters;
            const float eastEdge = westEdge + cellMeters;
            const float southEdge = northEdge + cellMeters;
            const auto& column = columns[south + 1][east + 1];
            // Overlap support across tile joins using the actual neighboring faces. Only the tile
            // containing the occupied side owns a wall, including where a passage ends at the join.
            appendHorizontalFaces(triangles, column, westEdge, northEdge, eastEdge, southEdge);
            if (east < 0 || east == width || south < 0 || south == width) {
                continue;
            }
            appendExposedWalls(triangles, column, columns[south + 1][east], {westEdge, northEdge},
                               {westEdge, southEdge});
            appendExposedWalls(triangles, column, columns[south + 1][east + 2], {eastEdge, southEdge},
                               {eastEdge, northEdge});
            appendExposedWalls(triangles, column, columns[south][east + 1], {eastEdge, northEdge},
                               {westEdge, northEdge});
            appendExposedWalls(triangles, column, columns[south + 2][east + 1], {westEdge, southEdge},
                               {eastEdge, southEdge});
        }
    }
}

} // namespace

JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                    double radiusMeters, glm::ivec2 minimumCell) {
    TileColumns columns{};
    JPH::TriangleList triangles;
    if (const auto uniform = readTileColumns(explorer, relief, radiusMeters, minimumCell, columns)) {
        constexpr float farEdge = (width + 1) * cellMeters;
        appendHorizontalFaces(triangles, *uniform, -cellMeters, -cellMeters, farEdge, farEdge);
    } else {
        appendMixedTile(triangles, columns);
    }
    const auto shape = JPH::MeshShapeSettings(triangles).Create();
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

} // namespace derivean::engine::surfaceExplorer
