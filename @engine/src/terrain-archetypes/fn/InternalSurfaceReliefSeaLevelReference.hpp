#pragma once

#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalSeaLevelReference.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <cstddef>

namespace derivean::engine::terrainArchetypes::detail {

// Chunked hydrosphere scan using the identical chunk boundaries and deep-ocean-preferring subcritical law as
// computePlanetColumnsSeaLevelDatumSingleThreaded (guaranteeing 0-ULP parity with PlanetColumns).
[[nodiscard]] inline double scanPlanetarySurfaceReliefSeaLevelReferenceMeters(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary) noexcept {
    if (!planetary.hasAuthoritativeSurfaceWater || !planetary.grid) {
        return 0.0;
    }
    const std::size_t cellCount = std::min(
        {static_cast<std::size_t>(planetary.grid->totalCellCount), planetary.hydrosphere.cellWaterDepthMeters.size(),
         planetary.hydrosphere.cellWaterSurfaceElevationMeters.size(), planetary.grid->cellAreasSquareMeters.size()});
    if (cellCount == 0U) {
        return 0.0;
    }

    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const bool hasTemperatures = planetary.cellSurfaceTemperaturesKelvin.size() >= cellCount;
    SeaLevelDatumAccumulators totalAccumulators{};
    for (std::size_t beginIndex = 0U; beginIndex < cellCount; beginIndex += chunkSize) {
        const std::size_t endIndex = std::min(beginIndex + chunkSize, cellCount);
        SeaLevelDatumAccumulators chunkAccumulators{};
        for (std::size_t index = beginIndex; index < endIndex; ++index) {
            const double temperatureKelvin =
                hasTemperatures
                    ? sanitizeFiniteDouble(static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[index]),
                                           defaultSurfaceTemperatureKelvin)
                    : defaultSurfaceTemperatureKelvin;
            accumulateSeaLevelDatumSample(chunkAccumulators, planetary.grid->cellAreasSquareMeters[index],
                                          static_cast<double>(planetary.hydrosphere.cellWaterDepthMeters[index]),
                                          temperatureKelvin,
                                          planetary.hydrosphere.cellWaterSurfaceElevationMeters[index]);
        }
        reduceSeaLevelDatumChunkTotals(totalAccumulators, summarizeSeaLevelDatumChunk(chunkAccumulators));
    }
    return finalizeSeaLevelDatumSums(totalAccumulators).seaLevelReferenceMeters;
}

// Resolves the authoritative deep-ocean-preferring subcritical sea-level datum [m] for a PlanetarySurfaceRelief,
// matching computePlanetColumnsSeaLevelDatum to 0 ULP. Amortizes O(N) scans to O(1) via a thread-local cache on
// versioned production snapshots (safe even when triangleCache == nullptr) and via triangleCache on synthetic fixtures.
[[nodiscard]] inline double resolvePlanetarySurfaceReliefSeaLevelReferenceMeters(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    DirectColumnTriangleCache* triangleCache = nullptr) noexcept {
    if (!planetary.hasAuthoritativeSurfaceWater) {
        return 0.0;
    }
    const bool hasProcessSourceColumns =
        planetary.processFields.valid && planetary.processFields.sourceColumns != nullptr;
    const DirectColumnTriangleCache::SeaLevelCacheKey cacheKey{
        .planetaryPointer = &planetary,
        .sourceColumnsPointer = hasProcessSourceColumns ? planetary.processFields.sourceColumns.get() : nullptr,
        .gridPointer = planetary.grid.get(),
        .planetSeed = planetary.planetSeed,
        .sourceRunIdentity = planetary.sourceRunIdentity,
        .sourceMatterRevision = planetary.sourceMatterRevision,
        .sourceCrustalSurfaceRevision = planetary.sourceCrustalSurfaceRevision,
        .hasProcessSourceColumns = hasProcessSourceColumns,
    };

    const bool hasSnapshotIdentity = planetary.sourceRunIdentity != 0U && planetary.sourceMatterRevision != 0U;

    struct ThreadLocalSeaLevelCache {
        DirectColumnTriangleCache::SeaLevelCacheKey key{};
        double seaLevelReferenceMeters = 0.0;
        bool valid = false;
    };

    thread_local ThreadLocalSeaLevelCache threadLocalCache{};
    if (hasSnapshotIdentity && threadLocalCache.valid && threadLocalCache.key == cacheKey) {
        return threadLocalCache.seaLevelReferenceMeters;
    }
    if (!hasSnapshotIdentity && triangleCache != nullptr && triangleCache->hasCachedSeaLevel &&
        triangleCache->cachedSeaLevelGeneration == triangleCache->generation &&
        triangleCache->cachedSeaLevelKey == cacheKey) {
        return triangleCache->cachedSeaLevelReferenceMeters;
    }

    const double resolvedSeaLevelMeters =
        hasProcessSourceColumns
            ? computePlanetColumnsSeaLevelDatumSingleThreaded(*planetary.processFields.sourceColumns)
                  .seaLevelReferenceMeters
            : scanPlanetarySurfaceReliefSeaLevelReferenceMeters(planetary);

    if (hasSnapshotIdentity) {
        threadLocalCache = ThreadLocalSeaLevelCache{
            .key = cacheKey,
            .seaLevelReferenceMeters = resolvedSeaLevelMeters,
            .valid = true,
        };
    } else if (triangleCache != nullptr) {
        triangleCache->cachedSeaLevelKey = cacheKey;
        triangleCache->cachedSeaLevelGeneration = triangleCache->generation;
        triangleCache->cachedSeaLevelReferenceMeters = resolvedSeaLevelMeters;
        triangleCache->hasCachedSeaLevel = true;
    }
    return resolvedSeaLevelMeters;
}

} // namespace derivean::engine::terrainArchetypes::detail
