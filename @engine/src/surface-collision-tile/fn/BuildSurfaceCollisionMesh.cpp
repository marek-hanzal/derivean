#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-relief/constant/SurfaceVoxelHeight.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <stdexcept>
#include <variant>
#include <vector>

namespace derivean::engine::surfaceExplorer {
namespace {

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
    // Match every boundary vertex of a mixed neighbor so Jolt welds flat seams cleanly.
    constexpr int width = detail::surfaceCollisionTileWidth;
    constexpr float cellMeters = detail::surfaceCollisionCellMeters;
    constexpr float side = width * cellMeters;
    triangles.reserve((hasSurfaceGap(column) ? 3U : 1U) * 4U * width);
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

[[nodiscard]] JPH::RefConst<JPH::Shape> buildMesh(const JPH::TriangleList& triangles) {
    const auto shape = JPH::MeshShapeSettings(triangles).Create();
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

} // namespace

namespace detail {

JPH::RefConst<JPH::Shape> buildMixedSurfaceCollisionTileShape(const SurfaceCollisionTileColumns& columns) {
    constexpr int width = surfaceCollisionTileWidth;
    constexpr float cellMeters = surfaceCollisionCellMeters;
    JPH::VertexList vertices;
    JPH::IndexedTriangleList triangles;
    constexpr int cornerStride = width + 1;
    vertices.reserve(static_cast<std::size_t>(cornerStride * cornerStride) * 2U);
    triangles.reserve(2U * width * width);

    // Every voxel corner sits on integer grid (eastGrid in [0..width], southGrid in [0..width], layer in Z).
    // Interning identical (eastGrid, southGrid, layer) corners shares exact vertex indices across adjacent coplanar
    // horizontal and vertical quads so Jolt computes identical active internal edges as TriangleList Indexify().
    struct CornerLayerEntry {
        std::int32_t layer = 0;
        JPH::uint32 vertexIndex = 0U;
    };

    struct CornerBucket {
        std::array<CornerLayerEntry, 4U> inlineEntries{};
        std::uint32_t inlineCount = 0U;
        std::vector<CornerLayerEntry> overflowEntries;
    };

    std::array<CornerBucket, static_cast<std::size_t>(cornerStride * cornerStride)> cornerBuckets{};

    const auto internCornerVertex = [&](int eastGrid, int southGrid, std::int32_t layer) -> JPH::uint32 {
        auto& bucket = cornerBuckets[static_cast<std::size_t>(southGrid * cornerStride + eastGrid)];
        for (std::uint32_t slot = 0U; slot < bucket.inlineCount; ++slot) {
            if (bucket.inlineEntries[slot].layer == layer) {
                return bucket.inlineEntries[slot].vertexIndex;
            }
        }
        for (const auto& entry : bucket.overflowEntries) {
            if (entry.layer == layer) {
                return entry.vertexIndex;
            }
        }
        const auto vertexIndex = static_cast<JPH::uint32>(vertices.size());
        vertices.emplace_back(static_cast<float>(eastGrid) * cellMeters, layerHeightMeters(layer),
                              static_cast<float>(southGrid) * cellMeters);
        if (bucket.inlineCount < bucket.inlineEntries.size()) {
            bucket.inlineEntries[bucket.inlineCount++] = CornerLayerEntry{layer, vertexIndex};
        } else {
            bucket.overflowEntries.push_back(CornerLayerEntry{layer, vertexIndex});
        }
        return vertexIndex;
    };

    const auto appendIndexedQuad = [&](JPH::uint32 first, JPH::uint32 second, JPH::uint32 third, JPH::uint32 fourth) {
        triangles.emplace_back(first, second, third);
        triangles.emplace_back(first, third, fourth);
    };

    for (int south = 0; south < width; ++south) {
        for (int east = 0; east < width; ++east) {
            const std::size_t rowIndex = static_cast<std::size_t>(south) + 1U;
            const std::size_t columnIndex = static_cast<std::size_t>(east) + 1U;
            const auto& column = columns[rowIndex][columnIndex];
            const auto appendHorizontalLayer = [&](std::int32_t layer, bool upward) {
                const int startSouth = upward ? south : (south + 1);
                const int endSouth = upward ? (south + 1) : south;
                appendIndexedQuad(
                    internCornerVertex(east, startSouth, layer), internCornerVertex(east, endSouth, layer),
                    internCornerVertex(east + 1, endSouth, layer), internCornerVertex(east + 1, startSouth, layer));
            };
            appendHorizontalLayer(column.topLayer, true);
            if (hasSurfaceGap(column)) {
                appendHorizontalLayer(column.floorLayer, true);
                appendHorizontalLayer(column.ceilingLayer, false);
            }
            const auto appendWalls = [&](const SurfaceVoxelColumn& outside, int startEast, int startSouth, int endEast,
                                         int endSouth) {
                forEachExposedSurfaceWall(column, outside, [&](std::int32_t bottomLayer, std::int32_t topLayer) {
                    appendIndexedQuad(internCornerVertex(startEast, startSouth, bottomLayer),
                                      internCornerVertex(endEast, endSouth, bottomLayer),
                                      internCornerVertex(endEast, endSouth, topLayer),
                                      internCornerVertex(startEast, startSouth, topLayer));
                });
            };
            appendWalls(columns[rowIndex][columnIndex - 1U], east, south, east, south + 1);
            appendWalls(columns[rowIndex][columnIndex + 1U], east + 1, south + 1, east + 1, south);
            appendWalls(columns[rowIndex - 1U][columnIndex], east + 1, south, east, south);
            appendWalls(columns[rowIndex + 1U][columnIndex], east, south + 1, east + 1, south + 1);
        }
    }
    const auto shape = JPH::MeshShapeSettings(vertices, triangles).Create();
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

JPH::RefConst<JPH::Shape> buildSingleSurfaceCollisionTileShape(const SurfaceCollisionTile& tile) {
    if (const auto* mesh = std::get_if<JPH::RefConst<JPH::Shape>>(&tile)) {
        return *mesh;
    }
    JPH::TriangleList triangles;
    appendUniformTile(triangles, std::get<SurfaceVoxelColumn>(tile));
    return buildMesh(triangles);
}

} // namespace detail

JPH::RefConst<JPH::Shape> buildSurfaceCollisionTile(const SurfaceExplorer& explorer, const SurfaceRelief* relief,
                                                    double radiusMeters, glm::ivec2 minimumCell) {
    return detail::buildSingleSurfaceCollisionTileShape(
        readSurfaceCollisionTile(explorer, relief, radiusMeters, minimumCell));
}

JPH::RefConst<JPH::Shape> buildSurfaceCollisionPatch(const SurfaceCollisionPatch& patch,
                                                     JPH::TempAllocator& allocator) {
    constexpr float side = smallestSurfaceChunkMeters;
    const auto& first = patch.tiles.front().front();
    if (const auto* column = std::get_if<SurfaceVoxelColumn>(&first)) {
        const bool uniform = std::ranges::all_of(patch.tiles, [&](const auto& row) {
            return std::ranges::all_of(row, [&](const auto& tile) {
                return tile == first;
            });
        });
        if (uniform) {
            constexpr float extent = SurfaceCollisionPatch::width * side;
            JPH::TriangleList triangles;
            appendHorizontalFaces(triangles, *column, 0.0f, 0.0f, extent, extent);
            return buildMesh(triangles);
        }
    }

    JPH::StaticCompoundShapeSettings settings;
    for (int south = 0; south < SurfaceCollisionPatch::width; ++south) {
        for (int east = 0; east < SurfaceCollisionPatch::width; ++east) {
            settings.AddShape({east * side, 0.0f, south * side}, JPH::Quat::sIdentity(),
                              detail::buildSingleSurfaceCollisionTileShape(
                                  patch.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]));
        }
    }
    const auto shape = settings.Create(allocator);
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}

} // namespace derivean::engine::surfaceExplorer
