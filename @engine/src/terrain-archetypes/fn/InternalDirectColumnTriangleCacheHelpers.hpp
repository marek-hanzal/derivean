#pragma once

#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "surface-relief/schema/PlanetarySurfaceRelief.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalColumnProvenanceHelpers.hpp"
#include "terrain-archetypes/fn/InternalDirectProcessCornerGather.hpp"
#include "terrain-archetypes/schema/DirectColumnTriangleCache.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::terrainArchetypes::detail {

[[nodiscard]] inline DirectColumnTriangleCache::ColumnCornerScalars gatherDirectColumnCornerScalars(
    const simulation::planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, double planetRadiusMeters,
    bool computeFallbackSignedConvergence) noexcept {
    const auto& cellAreas = columns.grid->cellAreasSquareMeters;
    const double cellArea = cellIndex < cellAreas.size() ? sanitizeNonNegativeDouble(cellAreas[cellIndex]) : 0.0;
    const double inverseCellArea = cellArea > 0.0 ? (1.0 / cellArea) : 0.0;

    DirectColumnTriangleCache::ColumnCornerScalars corner{};
    corner.lithosphereThicknessMeters = sanitizeNonNegativeDouble(readColumnScalarOrDefault(
        columns.lithosphereThicknessMeters, cellIndex, simulation::planetColumns::minimumLithosphereThicknessMeters));
    corner.crustalTotalThicknessMeters =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.crustalTotalThicknessMeters, cellIndex, 0.0));
    const double soilMass =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.soilRegolithMassKilograms, cellIndex, 0.0));
    corner.soilThicknessMeters =
        (soilMass * inverseCellArea) / simulation::planetColumns::soilRegolithDensityKilogramsPerCubicMeter;
    const double poreFluidPerSquareMeter =
        sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.crustalPoreFluidMassKilograms, cellIndex, 0.0)) *
        inverseCellArea;
    corner.poreMoistureFraction =
        poreFluidPerSquareMeter > 0.0
            ? std::clamp(poreFluidPerSquareMeter /
                             (poreFluidPerSquareMeter + referencePoreFluidSaturationMassPerSquareMeter),
                         0.0, 1.0)
            : 0.0;
    const double cornerWaterDepthMeters =
        (sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.waterMassKilograms, cellIndex, 0.0)) *
         inverseCellArea) /
        simulation::planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    if (cornerWaterDepthMeters < liquidWaterMinimumDepthMeters) {
        const double surfaceIceMass =
            sanitizeNonNegativeDouble(readColumnScalarOrDefault(columns.surfaceIceMassKilograms, cellIndex, 0.0));
        corner.snowMassKilogramsPerSquareMeter = surfaceIceMass * inverseCellArea;
    }

    const ColumnLithologyProvenance provenance = readColumnLithologyProvenance(columns, cellIndex, inverseCellArea);
    corner.basaltFraction = provenance.basaltFraction;
    corner.felsicFraction = provenance.felsicFraction;
    corner.carbonateFraction = provenance.carbonateFraction;
    corner.biogenicCarbonateFraction = provenance.biogenicCarbonateFraction;
    corner.surfaceIronFraction = provenance.surfaceIronFraction;
    corner.coarseSiliciclasticThicknessMeters = provenance.coarseSiliciclasticThicknessMeters;
    corner.fineSiliciclasticThicknessMeters = provenance.fineSiliciclasticThicknessMeters;
    corner.carbonateThicknessMeters = provenance.carbonateThicknessMeters;
    corner.evaporiteThicknessMeters = provenance.evaporiteThicknessMeters;
    corner.sedimentLithificationFraction = provenance.sedimentLithificationFraction;
    corner.glacialErosionDepthMeters = provenance.glacialErosionDepthMeters;
    corner.vegetationCarbonKilogramsPerSquareMeter = provenance.vegetationCarbonKilogramsPerSquareMeter;
    corner.extrusiveEdificeThicknessMeters = provenance.extrusiveEdificeThicknessMeters;

    corner.strainRatePerSecond = std::abs(readColumnScalarOrDefault(columns.strainRatePerSecond, cellIndex, 0.0));
    if (computeFallbackSignedConvergence) {
        corner.signedConvergencePerSecond =
            computeColumnSignedConvergencePerSecond(columns, cellIndex, planetRadiusMeters);
    }
    corner.lithosphereFabric = readColumnScalarOrDefault(columns.lithosphereFabric, cellIndex, 0.0);
    corner.liveThermalFluxWattsPerSquareMeter = sanitizeNonNegativeDouble(
        readColumnScalarOrDefault(columns.surfaceHeatFluxWattsPerSquareMeter, cellIndex, 0.0));
    return corner;
}

[[nodiscard]] inline DirectColumnTriangleCache::CachedTriangleEntry buildDirectColumnTriangleEntry(
    const surfaceExplorer::PlanetarySurfaceRelief& planetary, const std::array<std::uint32_t, 3U>& vertexCellIndices,
    double planetRadiusMeters) noexcept {
    DirectColumnTriangleCache::CachedTriangleEntry entry{};
    entry.planetaryPointer = &planetary;
    entry.planetRadiusMeters = planetRadiusMeters;
    entry.vertexCellIndices = vertexCellIndices;
    entry.valid = true;

    const std::size_t cellCount = planetary.cellElevationsMeters.size();
    entry.hasTemperatures = planetary.cellSurfaceTemperaturesKelvin.size() == cellCount;
    entry.hasLiquidFractions = planetary.cellLiquidMassFractions.size() == cellCount;
    entry.hasDamages = planetary.hasPlasticDamage && planetary.cellPlasticDamages.size() == cellCount;
    entry.hasSlopes = planetary.cellSlopeMagnitudes.size() == cellCount;

    const auto& sourceColumns = planetary.processFields.sourceColumns;
    entry.hasSourceColumns =
        sourceColumns && sourceColumns->grid && sourceColumns->columnCount() == planetary.grid->totalCellCount;
    entry.hasValidProcessFields =
        planetary.processFields.valid && planetary.processFields.columnCount() == planetary.grid->totalCellCount;
    const std::size_t directionCount = planetary.grid->cellDirections.size();
    entry.allCornersHaveDirections = vertexCellIndices[0U] < directionCount && vertexCellIndices[1U] < directionCount &&
                                     vertexCellIndices[2U] < directionCount;
    const std::size_t waterDepthCount = planetary.hydrosphere.cellWaterDepthMeters.size();
    const bool hydrosphereHasCells = planetary.hasAuthoritativeSurfaceWater && waterDepthCount > 0U &&
                                     planetary.hydrosphere.cellWaterSurfaceElevationMeters.size() == waterDepthCount &&
                                     vertexCellIndices[0U] < waterDepthCount &&
                                     vertexCellIndices[1U] < waterDepthCount && vertexCellIndices[2U] < waterDepthCount;

    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const std::uint32_t cellIndex = vertexCellIndices[corner];
        entry.vertexElevationsMeters[corner] = planetary.cellElevationsMeters[cellIndex];
        if (entry.hasTemperatures) {
            entry.vertexTemperaturesKelvin[corner] =
                static_cast<double>(planetary.cellSurfaceTemperaturesKelvin[cellIndex]);
        }
        if (entry.hasLiquidFractions) {
            entry.vertexLiquidFractions[corner] = static_cast<double>(planetary.cellLiquidMassFractions[cellIndex]);
        }
        if (entry.hasDamages) {
            entry.vertexDamages[corner] = static_cast<double>(planetary.cellPlasticDamages[cellIndex]);
        }
        if (entry.hasSlopes) {
            entry.vertexSlopes[corner] = static_cast<double>(planetary.cellSlopeMagnitudes[cellIndex]);
        }
        if (hydrosphereHasCells && planetary.hydrosphere.cellWaterDepthMeters[cellIndex] > 0.0f) {
            entry.hasAnyWetCorner = true;
        }
        if (entry.hasSourceColumns) {
            entry.columnCorners[corner] = gatherDirectColumnCornerScalars(*sourceColumns, cellIndex, planetRadiusMeters,
                                                                          !entry.hasValidProcessFields);
        }
        if (entry.hasValidProcessFields) {
            entry.processCorners[corner] = gatherDirectProcessCornerScalars(
                planetary, cellIndex, !entry.hasSourceColumns, entry.allCornersHaveDirections);
            if (entry.processCorners[corner].principalStrikeCoherence > 0.0f) {
                entry.allCornersZeroStrikeCoherence = false;
            }
        }
    }
    return entry;
}

[[nodiscard]] inline const DirectColumnTriangleCache::CachedTriangleEntry& acquireDirectColumnTriangleEntry(
    DirectColumnTriangleCache& triangleCache, const surfaceExplorer::PlanetarySurfaceRelief& planetary,
    const std::array<std::uint32_t, 3U>& vertexCellIndices, double planetRadiusMeters) noexcept {
    static_assert((DirectColumnTriangleCache::slotCapacity & (DirectColumnTriangleCache::slotCapacity - 1U)) == 0U);
    const std::uint32_t mixedKey = (vertexCellIndices[0U] * 2654435761U) ^ (vertexCellIndices[1U] * 2246822519U) ^
                                   (vertexCellIndices[2U] * 3266489917U);
    const std::size_t slotIndex = static_cast<std::size_t>(mixedKey) & (DirectColumnTriangleCache::slotCapacity - 1U);
    auto& slot = triangleCache.entries[slotIndex];
    if (slot.valid && slot.cachedGeneration == triangleCache.generation && slot.planetaryPointer == &planetary &&
        slot.vertexCellIndices == vertexCellIndices &&
        (slot.hasValidProcessFields || slot.planetRadiusMeters == planetRadiusMeters)) {
        return slot;
    }

    slot = buildDirectColumnTriangleEntry(planetary, vertexCellIndices, planetRadiusMeters);
    slot.cachedGeneration = triangleCache.generation;
    return slot;
}

} // namespace derivean::engine::terrainArchetypes::detail
