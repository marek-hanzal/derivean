#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-explorer/fn/SurfaceExplorerMotion.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::surfaceExplorer {

void rebuildSurfaceCollisionPatchTiles(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 firstTileCoordinates,
    const std::array<std::array<bool, SurfaceCollisionPatch::width>, SurfaceCollisionPatch::width>& rebuildMask,
    SurfaceCollisionPatch& patchInOut, const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    constexpr int width = detail::surfaceCollisionTileWidth;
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

    const detail::DynamicCollisionOverlayOverlap overlap = detail::detectDynamicCollisionOverlayOverlap(
        *relief, explorer, radiusMeters, regionMinimumMeters, regionMaximumMeters);
    const bool touchesDynamicOverlay = overlap.touchesLocalFlow || planetary.hasAuthoritativeMoltenSurface ||
                                       overlap.touchesLiveBolideCraters || overlap.touchesLiveSeismicEdits;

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

    detail::SurfaceCollisionTileColumns tileColumns{};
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
                uniform ? SurfaceCollisionTile{firstColumn}
                        : SurfaceCollisionTile{detail::buildMixedSurfaceCollisionTileShape(tileColumns)};
        }
    }
}

} // namespace derivean::engine::surfaceExplorer
