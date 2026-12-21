// Cohesive Jolt surface collision tile mesh builder (~481 lines): builds exact 0.25 m voxel top/wall collision
// meshes aligned with SurfaceRelief (including live bolide craters, seismic fissures/rockfalls, and local flow).
#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "seismic-mechanics/fn/EvaluateLiveSeismicLedger.hpp"
#include "surface-bolides/fn/EvaluateLiveBolideCraterLedger.hpp"
#include "surface-chunk-stream/constant/SurfaceChunkResolution.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "surface-relief/fn/PrepareChartRegionImpactCraters.hpp"
#include "surface-relief/fn/SurfaceVoxelColumn.hpp"

#include <Jolt/Physics/Collision/Shape/MeshShape.h>
#include <Jolt/Physics/Collision/Shape/StaticCompoundShape.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <glm/geometric.hpp>
#include <optional>
#include <stdexcept>
#include <vector>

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
    if (planetary.hasSurfaceGaps || planetary.hasImpactCraters || planetary.hasSolidifiedBasaltCrust) {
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

[[nodiscard]] std::optional<SurfaceVoxelColumn> readTileColumns(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    TileColumns& columns, const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters = nullptr,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle = nullptr) noexcept {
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
    const simulation::crustalImpacts::RegionalImpactCraterSet* activeRegionalCraters = nullptr;
    const SingleDelaunayTriangleRegion* activeSingleTriangle =
        (sharedSingleTriangle != nullptr && sharedSingleTriangle->valid) ? sharedSingleTriangle : nullptr;
    SingleDelaunayTriangleRegion localSingleTriangle{};
    if (sharedRegionalCraters != nullptr && sharedRegionalCraters->valid) {
        activeRegionalCraters = sharedRegionalCraters;
    } else {
        thread_local simulation::crustalImpacts::RegionalImpactCraterSet regionalImpactCraters{};
        prepareChartRegionImpactCraters(planetary, explorer, radiusMeters, tileMinimumMeters, tileMaximumMeters,
                                        regionalImpactCraters, &triangleHint,
                                        activeSingleTriangle == nullptr ? &localSingleTriangle : nullptr);
        activeRegionalCraters = regionalImpactCraters.valid ? &regionalImpactCraters : nullptr;
        if (activeSingleTriangle == nullptr && localSingleTriangle.valid) {
            activeSingleTriangle = &localSingleTriangle;
        }
    }
    for (int southOffset = 0; southOffset <= width + 1; ++southOffset) {
        for (int eastOffset = 0; eastOffset <= width + 1; ++eastOffset) {
            const auto center =
                readSurfaceVoxelCellCenterMeters(minimumCell + glm::ivec2{eastOffset - 1, southOffset - 1}) /
                radiusMeters;
            const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
            auto& column = columns[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)];
            column = tileTouchesDynamicOverlay
                         ? sampleSurfaceReliefWithHint(*relief, direction, triangleHint, nullptr, nullptr,
                                                       activeRegionalCraters, true, activeSingleTriangle)
                               .column
                         : samplePlanetarySurfaceWithHint(planetary, direction, triangleHint, nullptr, nullptr,
                                                          activeRegionalCraters, true, activeSingleTriangle)
                               .column;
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

[[nodiscard]] JPH::RefConst<JPH::Shape> buildMixedTileShape(const TileColumns& columns) {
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

SurfaceCollisionTile readSurfaceCollisionTile(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 minimumCell,
    const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    TileColumns columns{};
    if (const auto uniform = readTileColumns(explorer, relief, radiusMeters, minimumCell, columns,
                                             sharedRegionalCraters, sharedSingleTriangle)) {
        return *uniform;
    }
    return buildMixedTileShape(columns);
}

void rebuildSurfaceCollisionPatchTiles(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 firstTileCoordinates,
    const std::array<std::array<bool, SurfaceCollisionPatch::width>, SurfaceCollisionPatch::width>& rebuildMask,
    SurfaceCollisionPatch& patchInOut, const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    constexpr int patchWidth = SurfaceCollisionPatch::width;
    int minimumDirtyEast = patchWidth;
    int maximumDirtyEast = -1;
    int minimumDirtySouth = patchWidth;
    int maximumDirtySouth = -1;
    int dirtyCount = 0;
    for (int south = 0; south < patchWidth; ++south) {
        for (int east = 0; east < patchWidth; ++east) {
            if (!rebuildMask[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]) {
                continue;
            }
            minimumDirtyEast = std::min(minimumDirtyEast, east);
            maximumDirtyEast = std::max(maximumDirtyEast, east);
            minimumDirtySouth = std::min(minimumDirtySouth, south);
            maximumDirtySouth = std::max(maximumDirtySouth, south);
            ++dirtyCount;
        }
    }
    if (dirtyCount == 0) {
        return;
    }
    if (dirtyCount == 1 || relief == nullptr || !relief->planetaryCells ||
        !hasValidPlanetarySurfaceRelief(*relief->planetaryCells)) {
        for (int south = minimumDirtySouth; south <= maximumDirtySouth; ++south) {
            for (int east = minimumDirtyEast; east <= maximumDirtyEast; ++east) {
                if (!rebuildMask[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]) {
                    continue;
                }
                const glm::ivec2 tileCoordinates = firstTileCoordinates + glm::ivec2{east, south};
                patchInOut.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)] =
                    readSurfaceCollisionTile(explorer, relief, radiusMeters, width * tileCoordinates,
                                             sharedRegionalCraters, sharedSingleTriangle);
            }
        }
        return;
    }

    const auto& planetary = *relief->planetaryCells;
    const glm::ivec2 gridOriginCell =
        width * (firstTileCoordinates + glm::ivec2{minimumDirtyEast, minimumDirtySouth}) - glm::ivec2{1, 1};
    const int gridCellsEast = (maximumDirtyEast - minimumDirtyEast + 1) * width + 2;
    const int gridCellsSouth = (maximumDirtySouth - minimumDirtySouth + 1) * width + 2;
    const double inverseCellsPerMeter = 1.0 / static_cast<double>(surfaceCellsPerMeter);
    const glm::dvec2 regionMinimumMeters = glm::dvec2(gridOriginCell) * inverseCellsPerMeter;
    const glm::dvec2 regionMaximumMeters =
        glm::dvec2(gridOriginCell + glm::ivec2{gridCellsEast, gridCellsSouth}) * inverseCellsPerMeter;

    const bool touchesLocalFlow = relief->localFlow && hasValidLocalSurfaceFlowSnapshot(*relief->localFlow) &&
                                  chartBoundsOverlapLocalSurfaceFlow(*relief->localFlow, explorer, radiusMeters,
                                                                     regionMinimumMeters, regionMaximumMeters);
    const bool touchesLiveBolideCraters =
        relief->liveBolideCraters && surfaceBolides::hasActiveLiveBolideCraters(relief->liveBolideCraters.get()) &&
        surfaceBolides::chartBoundsOverlapLiveBolideCraters(*relief->liveBolideCraters, explorer, radiusMeters,
                                                            regionMinimumMeters, regionMaximumMeters);
    const bool touchesLiveSeismicEdits =
        relief->liveSeismicEdits && seismicMechanics::hasActiveLiveSeismicEdits(relief->liveSeismicEdits.get()) &&
        seismicMechanics::chartBoundsOverlapLiveSeismicEdits(*relief->liveSeismicEdits, explorer, radiusMeters,
                                                             regionMinimumMeters, regionMaximumMeters);
    const bool touchesDynamicOverlay = touchesLocalFlow || planetary.hasAuthoritativeMoltenSurface ||
                                       touchesLiveBolideCraters || touchesLiveSeismicEdits;

    // Sample every unique cell in the dirty bounding rectangle ONCE (e.g., 50x50 = 2,500 cells instead of 9*324 =
    // 2,916) and slice each 18x18 collision tile from the shared grid.
    std::vector<SurfaceVoxelColumn> sharedColumns(static_cast<std::size_t>(gridCellsSouth) *
                                                  static_cast<std::size_t>(gridCellsEast));
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    for (int southOffset = 0; southOffset < gridCellsSouth; ++southOffset) {
        const std::size_t rowBase = static_cast<std::size_t>(southOffset) * static_cast<std::size_t>(gridCellsEast);
        for (int eastOffset = 0; eastOffset < gridCellsEast; ++eastOffset) {
            const auto center =
                readSurfaceVoxelCellCenterMeters(gridOriginCell + glm::ivec2{eastOffset, southOffset}) / radiusMeters;
            const auto direction = glm::normalize(surfaceDirectionToWorld(explorer, {center.x, 1.0, center.y}));
            sharedColumns[rowBase + static_cast<std::size_t>(eastOffset)] =
                touchesDynamicOverlay
                    ? sampleSurfaceReliefWithHint(*relief, direction, triangleHint, nullptr, nullptr,
                                                  sharedRegionalCraters, true, sharedSingleTriangle)
                          .column
                    : samplePlanetarySurfaceWithHint(planetary, direction, triangleHint, nullptr, nullptr,
                                                     sharedRegionalCraters, true, sharedSingleTriangle)
                          .column;
        }
    }

    TileColumns tileColumns{};
    for (int south = minimumDirtySouth; south <= maximumDirtySouth; ++south) {
        for (int east = minimumDirtyEast; east <= maximumDirtyEast; ++east) {
            if (!rebuildMask[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]) {
                continue;
            }
            const int localOriginSouth = (south - minimumDirtySouth) * width;
            const int localOriginEast = (east - minimumDirtyEast) * width;
            bool uniform = true;
            SurfaceVoxelColumn firstColumn{};
            for (int southOffset = 0; southOffset <= width + 1; ++southOffset) {
                const std::size_t sourceRow =
                    static_cast<std::size_t>(localOriginSouth + southOffset) * static_cast<std::size_t>(gridCellsEast);
                for (int eastOffset = 0; eastOffset <= width + 1; ++eastOffset) {
                    const SurfaceVoxelColumn column =
                        sharedColumns[sourceRow + static_cast<std::size_t>(localOriginEast + eastOffset)];
                    tileColumns[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] = column;
                    if (southOffset == 0 && eastOffset == 0) {
                        firstColumn = column;
                    } else {
                        uniform = uniform && (column == firstColumn);
                    }
                }
            }
            patchInOut.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)] =
                uniform ? SurfaceCollisionTile{firstColumn} : SurfaceCollisionTile{buildMixedTileShape(tileColumns)};
        }
    }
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
