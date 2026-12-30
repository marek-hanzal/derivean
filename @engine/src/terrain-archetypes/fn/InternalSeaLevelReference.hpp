#pragma once

#include "column-climate/constant/ColumnClimateConstants.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

struct SeaLevelDatumChunkTotals {
    double deepOceanAreaSquareMeters = 0.0;
    double deepOceanWeightedElevationMeters = 0.0;
    double shallowWetAreaSquareMeters = 0.0;
    double shallowWetWeightedElevationMeters = 0.0;
};

struct PlanetColumnsSeaLevelDatum {
    double seaLevelReferenceMeters = 0.0;
    bool hasLiquidOcean = false;
};

struct SeaLevelDatumAccumulators {
    world::CompensatedSum deepArea{};
    world::CompensatedSum deepWeightedElevation{};
    world::CompensatedSum shallowArea{};
    world::CompensatedSum shallowWeightedElevation{};
};

inline void accumulateSeaLevelDatumSample(SeaLevelDatumAccumulators& accumulators, double cellArea,
                                          double waterDepthMeters, double temperatureKelvin,
                                          double waterSurfaceElevationMeters) noexcept {
    constexpr double deepOceanThresholdMeters = simulation::columnClimate::minimumActiveOceanDepthMeters;
    if (!std::isfinite(cellArea) || !(cellArea > 0.0) || !std::isfinite(waterDepthMeters) ||
        !(waterDepthMeters >= liquidWaterMinimumDepthMeters) ||
        !(temperatureKelvin < liquidWaterSupercriticalCutoffKelvin) || !std::isfinite(waterSurfaceElevationMeters)) {
        return;
    }
    if (waterDepthMeters > deepOceanThresholdMeters) {
        world::accumulate(accumulators.deepArea, cellArea);
        world::accumulate(accumulators.deepWeightedElevation, cellArea * waterSurfaceElevationMeters);
    } else {
        world::accumulate(accumulators.shallowArea, cellArea);
        world::accumulate(accumulators.shallowWeightedElevation, cellArea * waterSurfaceElevationMeters);
    }
}

[[nodiscard]] inline PlanetColumnsSeaLevelDatum finalizeSeaLevelDatumSums(
    const SeaLevelDatumAccumulators& accumulators) noexcept {
    const double deepAreaSum = world::combined(accumulators.deepArea);
    if (deepAreaSum > 0.0) {
        const double deepWeightedSum = world::combined(accumulators.deepWeightedElevation);
        return PlanetColumnsSeaLevelDatum{
            .seaLevelReferenceMeters = std::isfinite(deepWeightedSum) ? (deepWeightedSum / deepAreaSum) : 0.0,
            .hasLiquidOcean = true,
        };
    }
    const double shallowAreaSum = world::combined(accumulators.shallowArea);
    if (shallowAreaSum > 0.0) {
        const double shallowWeightedSum = world::combined(accumulators.shallowWeightedElevation);
        return PlanetColumnsSeaLevelDatum{
            .seaLevelReferenceMeters = std::isfinite(shallowWeightedSum) ? (shallowWeightedSum / shallowAreaSum) : 0.0,
            .hasLiquidOcean = true,
        };
    }
    return {};
}

[[nodiscard]] inline SeaLevelDatumChunkTotals accumulatePlanetColumnsSeaLevelChunk(
    const simulation::planetColumns::PlanetColumns& columns, std::size_t cellCount, std::size_t beginIndex,
    std::size_t endIndex) noexcept {
    constexpr double waterDensity = simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    const auto& grid = *columns.grid;
    const bool hasTemperatures = columns.surfaceTemperatureKelvin.size() >= cellCount;

    SeaLevelDatumAccumulators accumulators{};
    for (std::size_t index = beginIndex; index < endIndex; ++index) {
        const double cellArea = grid.cellAreasSquareMeters[index];
        const double waterMass = columns.waterMassKilograms[index];
        const double bedElevationMeters = columns.elevationMeters[index];
        if (!std::isfinite(cellArea) || !(cellArea > 0.0) || !std::isfinite(waterMass) || !(waterMass > 0.0) ||
            !std::isfinite(bedElevationMeters)) {
            continue;
        }
        const double temperatureKelvin = hasTemperatures ? sanitizeFiniteDouble(columns.surfaceTemperatureKelvin[index],
                                                                                defaultSurfaceTemperatureKelvin)
                                                         : defaultSurfaceTemperatureKelvin;
        const double waterDepthMeters = waterMass / (cellArea * waterDensity);
        accumulateSeaLevelDatumSample(accumulators, cellArea, waterDepthMeters, temperatureKelvin,
                                      bedElevationMeters + waterDepthMeters);
    }
    return SeaLevelDatumChunkTotals{
        .deepOceanAreaSquareMeters = world::combined(accumulators.deepArea),
        .deepOceanWeightedElevationMeters = world::combined(accumulators.deepWeightedElevation),
        .shallowWetAreaSquareMeters = world::combined(accumulators.shallowArea),
        .shallowWetWeightedElevationMeters = world::combined(accumulators.shallowWeightedElevation),
    };
}

inline void reduceSeaLevelDatumChunkTotals(SeaLevelDatumAccumulators& accumulators,
                                           const SeaLevelDatumChunkTotals& totals) noexcept {
    world::accumulate(accumulators.deepArea, totals.deepOceanAreaSquareMeters);
    world::accumulate(accumulators.deepWeightedElevation, totals.deepOceanWeightedElevationMeters);
    world::accumulate(accumulators.shallowArea, totals.shallowWetAreaSquareMeters);
    world::accumulate(accumulators.shallowWeightedElevation, totals.shallowWetWeightedElevationMeters);
}

[[nodiscard]] inline std::size_t resolvePlanetColumnsSeaLevelCellCount(
    const simulation::planetColumns::PlanetColumns& columns) noexcept {
    if (!columns.grid || columns.columnCount() == 0U || columns.waterMassKilograms.empty() ||
        columns.elevationMeters.empty()) {
        return 0U;
    }
    return std::min({static_cast<std::size_t>(columns.columnCount()), columns.elevationMeters.size(),
                     columns.waterMassKilograms.size(), columns.grid->cellAreasSquareMeters.size()});
}

// Allocation-free deterministic chunked sea-level datum (noexcept, bitwise identical to parallel reduction).
[[nodiscard]] inline PlanetColumnsSeaLevelDatum computePlanetColumnsSeaLevelDatumSingleThreaded(
    const simulation::planetColumns::PlanetColumns& columns) noexcept {
    const std::size_t cellCount = resolvePlanetColumnsSeaLevelCellCount(columns);
    if (cellCount == 0U) {
        return {};
    }
    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    SeaLevelDatumAccumulators accumulators{};
    for (std::size_t beginIndex = 0U; beginIndex < cellCount; beginIndex += chunkSize) {
        const std::size_t endIndex = std::min(beginIndex + chunkSize, cellCount);
        reduceSeaLevelDatumChunkTotals(accumulators,
                                       accumulatePlanetColumnsSeaLevelChunk(columns, cellCount, beginIndex, endIndex));
    }
    return finalizeSeaLevelDatumSums(accumulators);
}

// Deterministic area-weighted global ocean surface datum [m relative to equal-volume reference sphere] (bitwise 1T ==
// NT). Prefers deep subcritical ocean columns (> 50 m, matching simulation::columnClimate), falls back to shallower
// liquid water bodies (>= 5 cm) when only shallow seas exist, and returns 0.0 on dry or Hadean magma worlds.
[[nodiscard]] inline PlanetColumnsSeaLevelDatum computePlanetColumnsSeaLevelDatum(
    const simulation::planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) {
    if (workQueue == nullptr) {
        return computePlanetColumnsSeaLevelDatumSingleThreaded(columns);
    }
    const std::size_t cellCount = resolvePlanetColumnsSeaLevelCellCount(columns);
    if (cellCount == 0U) {
        return {};
    }
    const std::size_t chunkSize = simulation::planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = simulation::planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    simulation::planetColumns::DeterministicChunkBuffer<SeaLevelDatumChunkTotals> chunkTotals(chunkCount);
    SeaLevelDatumChunkTotals* chunkTotalsPointer = chunkTotals.data();

    simulation::planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            chunkTotalsPointer[chunkIndex] =
                accumulatePlanetColumnsSeaLevelChunk(columns, cellCount, beginIndex, endIndex);
        });

    SeaLevelDatumAccumulators accumulators{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        reduceSeaLevelDatumChunkTotals(accumulators, chunkTotalsPointer[chunkIndex]);
    }
    return finalizeSeaLevelDatumSums(accumulators);
}

[[nodiscard]] inline double computePlanetColumnsSeaLevelReferenceMeters(
    const simulation::planetColumns::PlanetColumns& columns, core::WorkQueue* workQueue = nullptr) {
    return computePlanetColumnsSeaLevelDatum(columns, workQueue).seaLevelReferenceMeters;
}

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

    const bool hasTemperatures = planetary.cellSurfaceTemperaturesKelvin.size() >= cellCount;
    SeaLevelDatumAccumulators accumulators{};
    for (std::size_t index = 0U; index < cellCount; ++index) {
        const double temperatureKelvin =
            hasTemperatures ? sanitizeFiniteDouble(static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[index]),
                                                   defaultSurfaceTemperatureKelvin)
                            : defaultSurfaceTemperatureKelvin;
        accumulateSeaLevelDatumSample(accumulators, planetary.grid->cellAreasSquareMeters[index],
                                      static_cast<double>(planetary.hydrosphere.cellWaterDepthMeters[index]),
                                      temperatureKelvin, planetary.hydrosphere.cellWaterSurfaceElevationMeters[index]);
    }
    return finalizeSeaLevelDatumSums(accumulators).seaLevelReferenceMeters;
}

// Resolves the authoritative global sea-level datum [m] for a PlanetarySurfaceRelief in O(1) on production relief
// (using processFields.referenceBaseElevationMeters when surface water is active) and via cached hydrosphere scan on
// synthetic relief fixtures without populated processFields (guaranteeing bitwise cached == uncached parity).
[[nodiscard]] inline double resolvePlanetarySurfaceReliefSeaLevelReferenceMeters(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    DirectColumnTriangleCache* triangleCache = nullptr) noexcept {
    if (!planetary.hasAuthoritativeSurfaceWater) {
        return 0.0;
    }
    if (planetary.processFields.valid && planetary.processFields.hasSurfaceHydrosphere &&
        std::isfinite(planetary.processFields.referenceBaseElevationMeters)) {
        return planetary.processFields.referenceBaseElevationMeters;
    }
    if (triangleCache != nullptr && triangleCache->cachedSeaLevelPlanetaryPointer == &planetary &&
        triangleCache->cachedSeaLevelGeneration == triangleCache->generation) {
        return triangleCache->cachedSeaLevelReferenceMeters;
    }
    const double resolvedSeaLevelMeters = scanPlanetarySurfaceReliefSeaLevelReferenceMeters(planetary);
    if (triangleCache != nullptr) {
        triangleCache->cachedSeaLevelPlanetaryPointer = &planetary;
        triangleCache->cachedSeaLevelGeneration = triangleCache->generation;
        triangleCache->cachedSeaLevelReferenceMeters = resolvedSeaLevelMeters;
    }
    return resolvedSeaLevelMeters;
}

} // namespace derivean::engine::terrainArchetypes::detail
