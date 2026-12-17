// Cohesive Jolt surface collision tile mesh builder (~285 lines): builds exact 0.25 m voxel top/wall collision
// meshes aligned with SurfaceRelief (including live bolide craters, seismic fissures/rockfalls, and local flow).
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>

#include <algorithm>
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

[[nodiscard]] std::optional<SurfaceVoxelColumn> findUniformPlanetaryColumn(const SurfaceExplorer& explorer,
                                                                           const PlanetarySurfaceRelief& planetary,
                                                                           double radiusMeters,
                                                                           glm::ivec2 minimumCell) noexcept {
    if (planetary.isUniformElevation) {
        return planetary.cellColumns.front();
    }
    if (planetary.hasSurfaceGaps || planetary.hasImpactCraters) {
        return std::nullopt;
    }
    const auto worldCorner = [&](int east, int south) {
        const auto chart = glm::dvec2(minimumCell + glm::ivec2{east, south}) / (radiusMeters * surfaceCellsPerMeter);
        return glm::normalize(surfaceDirectionToWorld(explorer, {chart.x, 1.0, chart.y}));
    };
    const std::array corners{worldCorner(-1, -1), worldCorner(width + 1, -1), worldCorner(-1, width + 1),
                             worldCorner(width + 1, width + 1)};
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    double firstElevation = 0.0;
    const auto firstSample = samplePlanetarySurfaceWithHint(planetary, corners.front(), triangleHint, &firstElevation);
    double minimumElevation = firstElevation;
    double maximumElevation = firstElevation;
    for (std::size_t cornerIndex = 1U; cornerIndex < corners.size(); ++cornerIndex) {
        double cornerElevation = 0.0;
        const auto sample =
            samplePlanetarySurfaceWithHint(planetary, corners[cornerIndex], triangleHint, &cornerElevation);
        if (sample.triangleIndex != firstSample.triangleIndex || sample.column != firstSample.column) {
            return std::nullopt;
        }
        minimumElevation = std::min(minimumElevation, cornerElevation);
        maximumElevation = std::max(maximumElevation, cornerElevation);
    }
    // Convex spherical Delaunay triangle under gnomonic projection guarantees interior elevations stay bounded.
    const double bandCenter = surfaceVoxelColumnElevationMeters(firstSample.column);
    const double safeHalfBand = 0.45 * surfaceVoxelHeightMeters;
    return (minimumElevation >= bandCenter - safeHalfBand && maximumElevation <= bandCenter + safeHalfBand)
               ? std::optional<SurfaceVoxelColumn>{firstSample.column}
               : std::nullopt;
}

[[nodiscard]] std::optional<SurfaceVoxelColumn> readTileColumns(const SurfaceExplorer& explorer,
                                                                const SurfaceRelief* relief, double radiusMeters,
                                                                glm::ivec2 minimumCell, TileColumns& columns) noexcept {
    if (!relief) {
        return SurfaceVoxelColumn{};
    }
    const double inverseCellsPerMeter = 1.0 / static_cast<double>(surfaceCellsPerMeter);
    const glm::dvec2 tileMinimumMeters = glm::dvec2(minimumCell - glm::ivec2{1, 1}) * inverseCellsPerMeter;
    const glm::dvec2 tileMaximumMeters =
        glm::dvec2(minimumCell + glm::ivec2{width + 1, width + 1}) * inverseCellsPerMeter;
    const bool tileTouchesLiveBolideCraters =
        relief->liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get()) &&
        surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief->liveBolideCraters, explorer, radiusMeters,
                                                            tileMinimumMeters, tileMaximumMeters);
    const bool tileTouchesLiveSeismicEdits =
        relief->liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get()) &&
        seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief->liveSeismicEdits, explorer, radiusMeters,
                                                             tileMinimumMeters, tileMaximumMeters);
    if (!relief->planetaryCells || !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        if (!tileTouchesLiveBolideCraters && !tileTouchesLiveSeismicEdits) {
            return relief->reference;
        }
        bool uniform = true;
        std::uint32_t triangleHint = invalidDelaunayTriangleHint;
        for (int southOffset = 0; southOffset <= width + 1; ++southOffset) {
            for (int eastOffset = 0; eastOffset <= width + 1; ++eastOffset) {
                const auto center =
                    readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{eastOffset - 1, southOffset - 1}) /
                    radiusMeters;
                const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
                auto& column = columns[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)];
                column = sampleSurfaceReliefWithHint(*relief, direction, triangleHint).column;
                uniform = uniform && column == columns.front().front();
            }
        }
        return uniform ? std::optional<SurfaceVoxelColumn>{columns.front().front()} : std::nullopt;
    }
    const auto& planetary = *relief->planetaryCells;
    const bool tileTouchesLocalFlow = relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
                                      chartBoundsOverlapLocalSurfaceFlow(*relief->localFlow, explorer, radiusMeters,
                                                                         tileMinimumMeters, tileMaximumMeters);
    // Keep Jolt collision 1:1 with rendered basalt magma-ocean crust relief even outside the 256 m local flow patch.
    const bool tileHasAuthoritativeMagmaCrust = planetary.hasAuthoritativeMoltenSurface;
    const bool tileTouchesDynamicOverlay = tileTouchesLocalFlow || tileHasAuthoritativeMagmaCrust ||
                                           tileTouchesLiveBolideCraters || tileTouchesLiveSeismicEdits;
    if (!tileTouchesDynamicOverlay) {
        if (const auto uniform = findUniformPlanetaryColumn(explorer, planetary, radiusMeters, minimumCell)) {
            return uniform;
        }
    }
    bool uniform = true;
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    for (int southOffset = 0; southOffset <= width + 1; ++southOffset) {
        for (int eastOffset = 0; eastOffset <= width + 1; ++eastOffset) {
            const auto center =
                readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{eastOffset - 1, southOffset - 1}) /
                radiusMeters;
            const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
            auto& column = columns[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)];
            column = tileTouchesDynamicOverlay
                         ? sampleSurfaceReliefWithHint(*relief, direction, triangleHint).column
                         : samplePlanetarySurfaceWithHint(planetary, direction, triangleHint).column;
            uniform = uniform && column == columns.front().front();
        }
    }
    return uniform ? std::optional<SurfaceVoxelColumn>{columns.front().front()} : std::nullopt;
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
    // Match every boundary vertex of a mixed neighbor so Jolt welds flat seams cleanly.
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
    triangles.reserve(2U * width * width);
    for (int south = 0; south < width; ++south) {
        for (int east = 0; east < width; ++east) {
            const float westEdge = static_cast<float>(east) * cellMeters;
            const float northEdge = static_cast<float>(south) * cellMeters;
            const float eastEdge = westEdge + cellMeters;
            const float southEdge = northEdge + cellMeters;
            const std::size_t rowIndex = static_cast<std::size_t>(south) + 1U;
            const std::size_t columnIndex = static_cast<std::size_t>(east) + 1U;
            const auto& column = columns[rowIndex][columnIndex];
            appendHorizontalFaces(triangles, column, westEdge, northEdge, eastEdge, southEdge);
            appendExposedWalls(triangles, column, columns[rowIndex][columnIndex - 1U], {westEdge, northEdge},
                               {westEdge, southEdge});
            appendExposedWalls(triangles, column, columns[rowIndex][columnIndex + 1U], {eastEdge, southEdge},
                               {eastEdge, northEdge});
            appendExposedWalls(triangles, column, columns[rowIndex - 1U][columnIndex], {eastEdge, northEdge},
                               {westEdge, northEdge});
            appendExposedWalls(triangles, column, columns[rowIndex + 1U][columnIndex], {westEdge, southEdge},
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
                              tileShape(patch.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]));
        }
    }
    const auto shape = settings.Create(allocator);
    if (shape.HasError()) {
        throw std::runtime_error(shape.GetError().c_str());
    }
    return shape.Get();
}
} // namespace derivean::engine::surfaceExplorer
