#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"
#include "world-grid/fn/WorldGrid.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>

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

template <typename Append> void forEachHorizontalFace(const SurfaceVoxelColumn& column, Append append) {
    append(layerHeightMeters(column.topLayer), true);
    if (hasSurfaceGap(column)) {
        append(layerHeightMeters(column.floorLayer), true);
        append(layerHeightMeters(column.ceilingLayer), false);
    }
}

void appendHorizontalFaces(JPH::TriangleList& triangles, const SurfaceVoxelColumn& column, float west, float north,
                           float east, float south) {
    forEachHorizontalFace(column, [&](float height, bool upward) {
        const float start = upward ? north : south;
        const float end = upward ? south : north;
        appendQuad(triangles, {west, height, start}, {west, height, end}, {east, height, end}, {east, height, start});
    });
}

void appendUniformTile(JPH::TriangleList& triangles, const SurfaceVoxelColumn& column) {
    // Match every boundary vertex of a mixed neighbor. Jolt cannot weld a long edge to
    // sixteen shorter edges, even when both faces are coplanar and share a body.
    constexpr float side = width * cellMeters;
    triangles.reserve((hasSurfaceGap(column) ? 3 : 1) * 4 * width);
    forEachHorizontalFace(column, [&](float height, bool upward) {
        const JPH::Float3 center{0.5f * side, height, 0.5f * side};
        const auto appendEdge = [&](JPH::Float3 start, JPH::Float3 end) {
            triangles.emplace_back(center, upward ? start : end, upward ? end : start);
        };
        for (int cell = 0; cell < width; ++cell) {
            const float start = static_cast<float>(cell) * cellMeters;
            const float end = start + cellMeters;
            appendEdge({0.0f, height, start}, {0.0f, height, end});
            appendEdge({start, height, side}, {end, height, side});
            appendEdge({side, height, end}, {side, height, start});
            appendEdge({end, height, 0.0f}, {start, height, 0.0f});
        }
    });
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
    triangles.reserve(2 * width * width);
    for (int south = 0; south < width; ++south) {
        for (int east = 0; east < width; ++east) {
            const float westEdge = static_cast<float>(east) * cellMeters;
            const float northEdge = static_cast<float>(south) * cellMeters;
            const float eastEdge = westEdge + cellMeters;
            const float southEdge = northEdge + cellMeters;
            const auto& column = columns[south + 1][east + 1];
            // The one-cell halo supplies neighboring occupancy only. Each face belongs to one tile.
            appendHorizontalFaces(triangles, column, westEdge, northEdge, eastEdge, southEdge);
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

[[nodiscard]] JPH::RefConst<JPH::Shape> buildMesh(const JPH::TriangleList& triangles) {
    const auto shape = JPH::MeshShapeSettings(triangles).Create();
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

[[nodiscard]] JPH::RefConst<JPH::Shape> tileShape(const SurfaceCollisionTile& tile) {
    if (const auto* mesh = std::get_if<JPH::RefConst<JPH::Shape>>(&tile)) {
        return *mesh;
    }
    JPH::TriangleList triangles;
    appendUniformTile(triangles, std::get<SurfaceVoxelColumn>(tile));
    return buildMesh(triangles);
}

} // namespace

SurfaceCollisionTile readSurfaceCollisionTile(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                              double radiusMeters, glm::ivec2 minimumCell) {
    TileColumns columns{};
    if (const auto uniform = readTileColumns(explorer, relief, radiusMeters, minimumCell, columns)) {
        return *uniform;
    }
    JPH::TriangleList triangles;
    appendMixedTile(triangles, columns);
    return buildMesh(triangles);
}

JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                    double radiusMeters, glm::ivec2 minimumCell) {
    return tileShape(readSurfaceCollisionTile(explorer, relief, radiusMeters, minimumCell));
}

JPH::RefConst<JPH::Shape> buildSurfaceCollisionPatch(const SurfaceCollisionPatch& patch,
                                                     JPH::TempAllocator& allocator) {
    constexpr float side = smallestSurfaceChunkMeters;
    const auto& first = patch.tiles.front().front();
    if (const auto* column = std::get_if<SurfaceVoxelColumn>(&first)) {
        bool uniform = true;
        for (const auto& row : patch.tiles) {
            for (const auto& tile : row) {
                uniform = uniform && tile == first;
            }
        }
        if (uniform) {
            constexpr float extent = SurfaceCollisionPatch::width * side;
            JPH::TriangleList triangles;
            appendHorizontalFaces(triangles, *column, 0.0f, 0.0f, extent, extent);
            return buildMesh(triangles);
        }
    }

    // Jolt 5.7.0 flushes InternalEdgeRemovingCollector at OnBodyEnd. Adjacent tiles must
    // share one body for a flat seam to be recognized as an internal edge.
    JPH::StaticCompoundShapeSettings settings;
    for (int south = 0; south < SurfaceCollisionPatch::width; ++south) {
        for (int east = 0; east < SurfaceCollisionPatch::width; ++east) {
            settings.AddShape({east * side, 0.0f, south * side}, JPH::Quat::sIdentity(),
                              tileShape(patch.tiles[south][east]));
        }
    }
    const auto shape = settings.Create(allocator);
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

} // namespace derivean::engine::surfaceExplorer
