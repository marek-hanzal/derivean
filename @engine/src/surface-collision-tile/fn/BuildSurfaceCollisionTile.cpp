#include "surface-collision-tile/fn/BuildSurfaceCollisionTile.hpp"

#include "surface-collision-tile/fn/InternalSurfaceCollisionTileHelpers.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/EvaluateSurfaceRelief.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::surfaceExplorer {

void rebuildSurfaceCollisionPatchTiles(
    const SurfaceExplorer& explorer, const SurfaceRelief* relief, double radiusMeters, glm::ivec2 firstTileCoordinates,
    const std::array<std::array<bool, SurfaceCollisionPatch::width>, SurfaceCollisionPatch::width>& rebuildMask,
    SurfaceCollisionPatch& patchInOut, const simulation::crustalImpacts::RegionalImpactCraterSet* sharedRegionalCraters,
    const SingleDelaunayTriangleRegion* sharedSingleTriangle) {
    constexpr int tileWidthCells = detail::surfaceCollisionTileWidth;
    constexpr int verticesPerSide = detail::surfaceCollisionTileVerticesPerSide;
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
                    readSurfaceCollisionTile(explorer, relief, radiusMeters, tileWidthCells * tileCoordinates,
                                             sharedRegionalCraters, sharedSingleTriangle);
            }
        }
        return;
    }

    const auto& planetary = *relief->planetaryCells;
    const glm::ivec2 gridOriginCorner =
        tileWidthCells * (firstTileCoordinates + glm::ivec2{minimumDirtyEast, minimumDirtySouth});
    const int gridVerticesEast = (maximumDirtyEast - minimumDirtyEast + 1) * tileWidthCells + 1;
    const int gridVerticesSouth = (maximumDirtySouth - minimumDirtySouth + 1) * tileWidthCells + 1;
    constexpr double inverseCellsPerMeter = 1.0 / static_cast<double>(surfaceCellsPerMeter);
    const glm::dvec2 regionMinimumMeters = glm::dvec2(gridOriginCorner) * inverseCellsPerMeter;
    const glm::dvec2 regionMaximumMeters =
        glm::dvec2(gridOriginCorner + glm::ivec2{gridVerticesEast - 1, gridVerticesSouth - 1}) * inverseCellsPerMeter;

    const detail::DynamicCollisionOverlayOverlap overlap = detail::detectDynamicCollisionOverlayOverlap(
        *relief, explorer, radiusMeters, regionMinimumMeters, regionMaximumMeters);
    const bool touchesDynamicOverlay = overlap.touchesLocalFlow || planetary.hasAuthoritativeMoltenSurface ||
                                       overlap.touchesLiveBolideCraters || overlap.touchesLiveSeismicEdits;

    // Sample every unique continuous corner vertex in the dirty rectangle ONCE (e.g., 49x49 = 2,401 corners instead
    // of 9*289 = 2,601) and slice each 17x17 continuous collision tile from the shared grid.
    std::vector<double> sharedElevations(static_cast<std::size_t>(gridVerticesSouth) *
                                         static_cast<std::size_t>(gridVerticesEast));
    std::uint32_t triangleHint = invalidDelaunayTriangleHint;
    terrainArchetypes::DirectColumnTriangleCache patchTriangleCache{};
    for (int southOffset = 0; southOffset < gridVerticesSouth; ++southOffset) {
        const std::size_t rowBase = static_cast<std::size_t>(southOffset) * static_cast<std::size_t>(gridVerticesEast);
        for (int eastOffset = 0; eastOffset < gridVerticesEast; ++eastOffset) {
            sharedElevations[rowBase + static_cast<std::size_t>(eastOffset)] =
                detail::sampleSurfaceCollisionCornerElevationMeters(
                    explorer, *relief, planetary, radiusMeters, gridOriginCorner + glm::ivec2{eastOffset, southOffset},
                    touchesDynamicOverlay, triangleHint, sharedRegionalCraters, sharedSingleTriangle,
                    &patchTriangleCache);
        }
    }

    detail::SurfaceCollisionTileElevations tileElevations{};
    for (int south = minimumDirtySouth; south <= maximumDirtySouth; ++south) {
        for (int east = minimumDirtyEast; east <= maximumDirtyEast; ++east) {
            if (!rebuildMask[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)]) {
                continue;
            }
            const int localOriginSouth = (south - minimumDirtySouth) * tileWidthCells;
            const int localOriginEast = (east - minimumDirtyEast) * tileWidthCells;
            double minimumElevationMeters = std::numeric_limits<double>::infinity();
            double maximumElevationMeters = -std::numeric_limits<double>::infinity();
            for (int southOffset = 0; southOffset < verticesPerSide; ++southOffset) {
                const std::size_t sourceRow = static_cast<std::size_t>(localOriginSouth + southOffset) *
                                              static_cast<std::size_t>(gridVerticesEast);
                for (int eastOffset = 0; eastOffset < verticesPerSide; ++eastOffset) {
                    const double elevationMeters =
                        sharedElevations[sourceRow + static_cast<std::size_t>(localOriginEast + eastOffset)];
                    minimumElevationMeters = std::min(minimumElevationMeters, elevationMeters);
                    maximumElevationMeters = std::max(maximumElevationMeters, elevationMeters);
                    tileElevations[static_cast<std::size_t>(southOffset)][static_cast<std::size_t>(eastOffset)] =
                        static_cast<float>(elevationMeters);
                }
            }
            patchInOut.tiles[static_cast<std::size_t>(south)][static_cast<std::size_t>(east)] =
                detail::finalizeSurfaceCollisionTile(tileElevations, minimumElevationMeters, maximumElevationMeters);
        }
    }
}

} // namespace derivean::engine::surfaceExplorer
