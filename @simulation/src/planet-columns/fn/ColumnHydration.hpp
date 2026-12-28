#pragma once

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>

namespace derivean::simulation::planetColumns {

// Smooth scale-free planetary surface-hydration fraction in [0, 1] shared identically by plate-tectonic hydrothermal
// fault weakening (Tackley 2000; Kohlstedt, Evans & Mackwell 1995) and oceanic elastic-core flexure (Watts 2001;
// Mackwell, Zimmerman & Kohlstedt 1998; Sandwell & Schubert 1992; Wagner & Pruss 2002 IAPWS-95; docs/credits.md).
// Combines accessible silicate-normalized water mass fraction (surface oceans + atmospheric vapor + 25% shallow mantle
// volatile reserve, half-saturation 1e-5) with the liquid-water thermal stability window:
//  - Cold freezing smoothstep [253.15 K, 273.15 K] (0 -> 1): frozen cryospheres (e.g., 210 K Mars) evaluate dry (0.0).
//  - Supercritical steam smoothstep [587.096 K, 647.096 K] (1 -> 0): supercritical Venus evaluates dry (0.0).
// Vacuum Earth analytical controls (enableAtmosphere == false) retain hydrated-Earth reference behavior (1.0).
[[nodiscard]] inline double computePlanetarySurfaceHydrationFraction(
    const PlanetColumns& columns, double planetarySurfaceTemperatureKelvin,
    double precomputedSpatialSurfaceWaterMassKilograms = -1.0) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return 1.0;
    }

    double spatialWaterMassKilograms = precomputedSpatialSurfaceWaterMassKilograms;
    if (spatialWaterMassKilograms < 0.0) {
        world::CompensatedSum waterSum{};
        for (const double columnWater : columns.waterMassKilograms) {
            if (columnWater > 0.0) {
                world::accumulate(waterSum, columnWater);
            }
        }
        spatialWaterMassKilograms = world::combined(waterSum);
    }

    const double silicateMassKilograms =
        std::max(1.0, columns.parameters.totalMassKilograms * (1.0 - columns.parameters.ironMassFraction));
    const double accessibleWaterMassKilograms = std::max(0.0, spatialWaterMassKilograms) +
                                                std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms) +
                                                std::max(0.0, columns.atmosphere.atmosphericWaterVaporMassKilograms) +
                                                0.25 * std::max(0.0, columns.atmosphere.mantleWaterMassKilograms);
    const double accessibleWaterFraction = accessibleWaterMassKilograms / silicateMassKilograms;
    const double waterInventoryFactor =
        accessibleWaterFraction / (accessibleWaterFraction + hydrationHalfSaturationWaterMassFraction);

    double coldLiquidWaterFactor = 0.0;
    if (planetarySurfaceTemperatureKelvin >= planetaryHydrationFreezingUpperTemperatureKelvin) {
        coldLiquidWaterFactor = 1.0;
    } else if (planetarySurfaceTemperatureKelvin > planetaryHydrationFreezingLowerTemperatureKelvin) {
        const double freezingSpanKelvin =
            planetaryHydrationFreezingUpperTemperatureKelvin - planetaryHydrationFreezingLowerTemperatureKelvin;
        const double normalizedFreezing = std::clamp(
            (planetarySurfaceTemperatureKelvin - planetaryHydrationFreezingLowerTemperatureKelvin) / freezingSpanKelvin,
            0.0, 1.0);
        coldLiquidWaterFactor = normalizedFreezing * normalizedFreezing * (3.0 - 2.0 * normalizedFreezing);
    }

    double subcriticalLiquidWaterFactor = 1.0;
    if (planetarySurfaceTemperatureKelvin >= planetaryHydrationSupercriticalUpperTemperatureKelvin) {
        subcriticalLiquidWaterFactor = 0.0;
    } else if (planetarySurfaceTemperatureKelvin > planetaryHydrationSupercriticalLowerTemperatureKelvin) {
        const double supercriticalSpanKelvin = planetaryHydrationSupercriticalUpperTemperatureKelvin -
                                               planetaryHydrationSupercriticalLowerTemperatureKelvin;
        const double normalizedSupercritical =
            std::clamp((planetarySurfaceTemperatureKelvin - planetaryHydrationSupercriticalLowerTemperatureKelvin) /
                           supercriticalSpanKelvin,
                       0.0, 1.0);
        subcriticalLiquidWaterFactor =
            1.0 - normalizedSupercritical * normalizedSupercritical * (3.0 - 2.0 * normalizedSupercritical);
    }

    return waterInventoryFactor * coldLiquidWaterFactor * subcriticalLiquidWaterFactor;
}

// Evaluates solid-angle-weighted global planetary surface-hydration fraction in [0, 1] in one deterministic O(N) pass
// (1T == NT bitwise identical) so batch callers avoid per-column water scans while remaining consistent with plate
// driving forces and spherical flexure.
[[nodiscard]] inline double computePlanetaryMeanSurfaceHydrationFraction(const PlanetColumns& columns,
                                                                         core::WorkQueue* workQueue = nullptr) {
    if (!columns.parameters.enableAtmosphere || !columns.grid || columns.columnCount() == 0U) {
        return 1.0;
    }
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    const std::size_t cellChunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t cellChunkCount = computeDeterministicChunkCount(cellCount, cellChunkSize);
    DeterministicChunkBuffer<double> chunkSolidAngle(cellChunkCount, 0.0);
    DeterministicChunkBuffer<double> chunkSurfaceWeighted(cellChunkCount, 0.0);
    DeterministicChunkBuffer<double> chunkWaterMass(cellChunkCount, 0.0);
    dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localSolidAngle{};
            world::CompensatedSum localSurfaceWeighted{};
            world::CompensatedSum localWaterMass{};
            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const double solidAngle = grid.cellSolidAnglesSteradians[cellIndex];
                world::accumulate(localSolidAngle, solidAngle);
                world::accumulate(localSurfaceWeighted, solidAngle * columns.surfaceTemperatureKelvin[cellIndex]);
                world::accumulate(localWaterMass, std::max(0.0, columns.waterMassKilograms[cellIndex]));
            }
            chunkSolidAngle[chunkIndex] = world::combined(localSolidAngle);
            chunkSurfaceWeighted[chunkIndex] = world::combined(localSurfaceWeighted);
            chunkWaterMass[chunkIndex] = world::combined(localWaterMass);
        });
    const double totalSolidAngle = sumDeterministicChunkTotals(chunkSolidAngle.span());
    const double meanSurfaceTemperatureKelvin =
        totalSolidAngle > 0.0 ? (sumDeterministicChunkTotals(chunkSurfaceWeighted.span()) / totalSolidAngle)
                              : columns.surfaceTemperatureKelvin[0U];
    const double totalSpatialWaterMassKilograms = sumDeterministicChunkTotals(chunkWaterMass.span());
    return computePlanetarySurfaceHydrationFraction(columns, meanSurfaceTemperatureKelvin,
                                                    totalSpatialWaterMassKilograms);
}

} // namespace derivean::simulation::planetColumns
