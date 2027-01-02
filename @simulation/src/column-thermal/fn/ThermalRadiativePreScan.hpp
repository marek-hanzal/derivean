// Register-bounded Google Highway SIMD thermal radiative pre-scan (258 lines; see docs/credits.md: Google Highway).
// compensated sums into two L1-resident passes (7 + 2 HighwayCompensatedAccumulators) with exact 1T == NT parity.
#pragma once

#include "column-hydrosphere/fn/HighwayColumnSurfaceBondAlbedo.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/HighwayCompensatedReduction.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <hwy/highway.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>

namespace derivean::simulation::columnThermal::detail {

struct ThermalColumnRadiativePreScan {
    std::uint32_t thinLidColumnCount = 0U;
    std::uint32_t activeFluidLidColumnCount = 0U;
    std::uint8_t hasAnyMoltenSurfaceColumn = 0U;
    double minimumSurfaceTemperatureKelvin = std::numeric_limits<double>::infinity();
    double maximumSurfaceTemperatureKelvin = -std::numeric_limits<double>::infinity();
    double totalSolidAngle = 0.0;
    double totalMantleMassKilograms = 0.0;
    double totalBasaltMassKilograms = 0.0;
    double totalFelsicMassKilograms = 0.0;
    double totalInsolationSolidAngle = 0.0;
    double totalSpatialSurfaceWaterMassKilograms = 0.0;
    double initialWeightedSurfaceTemperature = 0.0;
    double initialWeightedLiquidFraction = 0.0;
    double weightedBareBondAlbedo = 0.0;
};

[[nodiscard]] inline ThermalColumnRadiativePreScan scanThermalColumnRadiativeInputsDeterministic(
    const planetColumns::PlanetColumns& columns, std::span<const double> latitudeFactors, core::WorkQueue* workQueue) {
    const auto& grid = *columns.grid;
    const std::uint32_t count = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(count);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(count, chunkSize);
    planetColumns::DeterministicChunkBuffer<ThermalColumnRadiativePreScan> chunkBuffer(chunkCount);
    ThermalColumnRadiativePreScan* chunkResults = chunkBuffer.data();
    const double* latitudeFactorData = latitudeFactors.empty() ? nullptr : latitudeFactors.data();
    const double* solidAngles = grid.cellSolidAnglesSteradians.data();
    const double* liquidFractionData = columns.surfaceLiquidFraction.data();
    const double* lithosphereData = columns.lithosphereThicknessMeters.data();
    const double* surfaceTemperatureData = columns.surfaceTemperatureKelvin.data();
    const double* mantleMassData = columns.mantleMassKilograms.data();
    const double* basaltMassData = columns.basaltMassKilograms.data();
    const double* felsicMassData = columns.felsicMassKilograms.data();
    const double* waterMassData = columns.waterMassKilograms.data();

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            namespace highway = hwy::HWY_NAMESPACE;
            const highway::ScalableTag<double> doubleTag;
            const std::size_t laneCount = highway::Lanes(doubleTag);
            const auto zero = highway::Zero(doubleTag);

            std::uint32_t thinLidCount = 0U;
            std::uint32_t activeFluidLidCount = 0U;
            std::uint8_t hasMoltenSurface = 0U;
            double minimumSurfaceTemperature = std::numeric_limits<double>::infinity();
            double maximumSurfaceTemperature = -std::numeric_limits<double>::infinity();
            world::CompensatedSum solidAngleSum{};
            world::CompensatedSum mantleMassSum{};
            world::CompensatedSum basaltMassSum{};
            world::CompensatedSum felsicMassSum{};
            world::CompensatedSum insolationSolidAngleSum{};
            world::CompensatedSum surfaceWaterMassSum{};
            world::CompensatedSum weightedSurfaceTemperatureSum{};
            world::CompensatedSum weightedLiquidFractionSum{};
            world::CompensatedSum weightedBareAlbedoSum{};

            // Sub-pass 1: thermal lid diagnostics and 7 core compensated totals (zero register spills).
            std::size_t cellIndex = beginIndex;
            if (laneCount <= 16U) {
                const auto thinLidThreshold = highway::Set(doubleTag, 2000.0);
                const auto percolationThreshold = highway::Set(doubleTag, planetColumns::crustMeltPercolationThreshold);
                const auto accessibleTemperature =
                    highway::Set(doubleTag, planetColumns::surfaceAccessibleFluidLidTemperatureKelvin);
                const auto accessibleThickness =
                    highway::Set(doubleTag, planetColumns::surfaceAccessibleFluidLidThicknessMeters);
                const auto basaltSolidus = highway::Set(doubleTag, planetColumns::basaltSolidusTemperatureKelvin);
                auto minimumTemperatureVector = highway::Set(doubleTag, minimumSurfaceTemperature);
                auto maximumTemperatureVector = highway::Set(doubleTag, maximumSurfaceTemperature);
                planetColumns::HighwayCompensatedAccumulator solidAngleAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator mantleMassAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator basaltMassAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator felsicMassAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator waterMassAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedTemperatureAccumulator(doubleTag);
                planetColumns::HighwayCompensatedAccumulator weightedLiquidAccumulator(doubleTag);
                for (; cellIndex + laneCount <= endIndex; cellIndex += laneCount) {
                    const auto liquidFraction = highway::LoadU(doubleTag, liquidFractionData + cellIndex);
                    const auto lithosphereMeters = highway::LoadU(doubleTag, lithosphereData + cellIndex);
                    const auto surfaceTemperature = highway::LoadU(doubleTag, surfaceTemperatureData + cellIndex);
                    minimumTemperatureVector = highway::Min(minimumTemperatureVector, surfaceTemperature);
                    maximumTemperatureVector = highway::Max(maximumTemperatureVector, surfaceTemperature);
                    const auto surfaceAccessibleMask =
                        highway::Or(highway::Gt(surfaceTemperature, accessibleTemperature),
                                    highway::Lt(lithosphereMeters, accessibleThickness));
                    const auto thinLidMask = highway::Or(
                        highway::Lt(lithosphereMeters, thinLidThreshold),
                        highway::And(highway::Gt(liquidFraction, percolationThreshold), surfaceAccessibleMask));
                    thinLidCount += static_cast<std::uint32_t>(highway::CountTrue(doubleTag, thinLidMask));
                    const auto hotBasaltMask = highway::Gt(surfaceTemperature, basaltSolidus);
                    const auto allFiniteMask = highway::And(
                        highway::IsFinite(surfaceTemperature),
                        highway::And(highway::IsFinite(liquidFraction), highway::IsFinite(lithosphereMeters)));
                    const auto moltenMask =
                        highway::Or(hotBasaltMask, highway::And(highway::And(allFiniteMask, surfaceAccessibleMask),
                                                                highway::Gt(liquidFraction, zero)));
                    if (!highway::AllFalse(doubleTag, moltenMask)) {
                        hasMoltenSurface = 1U;
                    }
                    if (!highway::AllFalse(doubleTag, hotBasaltMask)) {
                        activeFluidLidCount += static_cast<std::uint32_t>(highway::CountTrue(doubleTag, hotBasaltMask));
                    }
                    const auto mobilityCheckMask = highway::AndNot(hotBasaltMask, surfaceAccessibleMask);
                    if (!highway::AllFalse(doubleTag, mobilityCheckMask)) {
                        for (std::size_t lane = 0U; lane < laneCount; ++lane) {
                            const std::size_t laneColumn = cellIndex + lane;
                            if (!(surfaceTemperatureData[laneColumn] > planetColumns::basaltSolidusTemperatureKelvin) &&
                                planetColumns::hasSurfaceAccessibleFluidLidMelt(surfaceTemperatureData[laneColumn],
                                                                                liquidFractionData[laneColumn],
                                                                                lithosphereData[laneColumn])) {
                                ++activeFluidLidCount;
                            }
                        }
                    }
                    const auto solidAngle = highway::LoadU(doubleTag, solidAngles + cellIndex);
                    solidAngleAccumulator.accumulate(solidAngle);
                    mantleMassAccumulator.accumulate(
                        highway::Max(zero, highway::LoadU(doubleTag, mantleMassData + cellIndex)));
                    basaltMassAccumulator.accumulate(
                        highway::Max(zero, highway::LoadU(doubleTag, basaltMassData + cellIndex)));
                    felsicMassAccumulator.accumulate(
                        highway::Max(zero, highway::LoadU(doubleTag, felsicMassData + cellIndex)));
                    const auto waterMass = highway::LoadU(doubleTag, waterMassData + cellIndex);
                    waterMassAccumulator.accumulate(highway::IfThenElseZero(highway::Gt(waterMass, zero), waterMass));
                    weightedTemperatureAccumulator.accumulate(highway::Mul(solidAngle, surfaceTemperature));
                    weightedLiquidAccumulator.accumulate(highway::Mul(solidAngle, liquidFraction));
                }
                minimumSurfaceTemperature =
                    std::min(minimumSurfaceTemperature, highway::ReduceMin(doubleTag, minimumTemperatureVector));
                maximumSurfaceTemperature =
                    std::max(maximumSurfaceTemperature, highway::ReduceMax(doubleTag, maximumTemperatureVector));
                solidAngleAccumulator.flushInto(solidAngleSum);
                mantleMassAccumulator.flushInto(mantleMassSum);
                basaltMassAccumulator.flushInto(basaltMassSum);
                felsicMassAccumulator.flushInto(felsicMassSum);
                waterMassAccumulator.flushInto(surfaceWaterMassSum);
                weightedTemperatureAccumulator.flushInto(weightedSurfaceTemperatureSum);
                weightedLiquidAccumulator.flushInto(weightedLiquidFractionSum);
            }
            for (; cellIndex < endIndex; ++cellIndex) {
                const double liquidFraction = liquidFractionData[cellIndex];
                const double lithosphereMeters = lithosphereData[cellIndex];
                const double surfaceTemperature = surfaceTemperatureData[cellIndex];
                minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, surfaceTemperature);
                maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, surfaceTemperature);
                if (lithosphereMeters < 2000.0 || planetColumns::hasSurfaceAccessiblePercolatingMelt(
                                                      surfaceTemperature, liquidFraction, lithosphereMeters)) {
                    ++thinLidCount;
                }
                if (planetColumns::computeSurfaceAccessibleCrustMeltFraction(surfaceTemperature, liquidFraction,
                                                                             lithosphereMeters) > 0.0 ||
                    surfaceTemperature > planetColumns::basaltSolidusTemperatureKelvin) {
                    hasMoltenSurface = 1U;
                }
                if (planetColumns::hasSurfaceAccessibleFluidLidMelt(surfaceTemperature, liquidFraction,
                                                                    lithosphereMeters)) {
                    ++activeFluidLidCount;
                }
                const double solidAngle = solidAngles[cellIndex];
                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(mantleMassSum, std::max(0.0, mantleMassData[cellIndex]));
                world::accumulate(basaltMassSum, std::max(0.0, basaltMassData[cellIndex]));
                world::accumulate(felsicMassSum, std::max(0.0, felsicMassData[cellIndex]));
                if (waterMassData[cellIndex] > 0.0) {
                    world::accumulate(surfaceWaterMassSum, waterMassData[cellIndex]);
                }
                world::accumulate(weightedSurfaceTemperatureSum, solidAngle * surfaceTemperature);
                world::accumulate(weightedLiquidFractionSum, solidAngle * liquidFraction);
            }

            // Sub-pass 2: insolation-weighted bare surface Bond albedo (2 accumulators, L1-resident arrays).
            columnHydrosphere::detail::accumulateSnowFreeBareBondAlbedoRangeHighway(
                columns, latitudeFactorData, beginIndex, endIndex, insolationSolidAngleSum, weightedBareAlbedoSum);

            chunkResults[chunkIndex] = ThermalColumnRadiativePreScan{
                .thinLidColumnCount = thinLidCount,
                .activeFluidLidColumnCount = activeFluidLidCount,
                .hasAnyMoltenSurfaceColumn = hasMoltenSurface,
                .minimumSurfaceTemperatureKelvin = minimumSurfaceTemperature,
                .maximumSurfaceTemperatureKelvin = maximumSurfaceTemperature,
                .totalSolidAngle = world::combined(solidAngleSum),
                .totalMantleMassKilograms = world::combined(mantleMassSum),
                .totalBasaltMassKilograms = world::combined(basaltMassSum),
                .totalFelsicMassKilograms = world::combined(felsicMassSum),
                .totalInsolationSolidAngle = world::combined(insolationSolidAngleSum),
                .totalSpatialSurfaceWaterMassKilograms = world::combined(surfaceWaterMassSum),
                .initialWeightedSurfaceTemperature = world::combined(weightedSurfaceTemperatureSum),
                .initialWeightedLiquidFraction = world::combined(weightedLiquidFractionSum),
                .weightedBareBondAlbedo = world::combined(weightedBareAlbedoSum),
            };
        });

    ThermalColumnRadiativePreScan merged{};
    world::CompensatedSum solidAngleSum{};
    world::CompensatedSum mantleMassSum{};
    world::CompensatedSum basaltMassSum{};
    world::CompensatedSum felsicMassSum{};
    world::CompensatedSum insolationSolidAngleSum{};
    world::CompensatedSum surfaceWaterMassSum{};
    world::CompensatedSum weightedSurfaceTemperatureSum{};
    world::CompensatedSum weightedLiquidFractionSum{};
    world::CompensatedSum weightedBareAlbedoSum{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        const auto& chunk = chunkResults[chunkIndex];
        merged.thinLidColumnCount += chunk.thinLidColumnCount;
        merged.activeFluidLidColumnCount += chunk.activeFluidLidColumnCount;
        merged.hasAnyMoltenSurfaceColumn =
            static_cast<std::uint8_t>(merged.hasAnyMoltenSurfaceColumn | chunk.hasAnyMoltenSurfaceColumn);
        merged.minimumSurfaceTemperatureKelvin =
            std::min(merged.minimumSurfaceTemperatureKelvin, chunk.minimumSurfaceTemperatureKelvin);
        merged.maximumSurfaceTemperatureKelvin =
            std::max(merged.maximumSurfaceTemperatureKelvin, chunk.maximumSurfaceTemperatureKelvin);
        world::accumulate(solidAngleSum, chunk.totalSolidAngle);
        world::accumulate(mantleMassSum, chunk.totalMantleMassKilograms);
        world::accumulate(basaltMassSum, chunk.totalBasaltMassKilograms);
        world::accumulate(felsicMassSum, chunk.totalFelsicMassKilograms);
        world::accumulate(insolationSolidAngleSum, chunk.totalInsolationSolidAngle);
        world::accumulate(surfaceWaterMassSum, chunk.totalSpatialSurfaceWaterMassKilograms);
        world::accumulate(weightedSurfaceTemperatureSum, chunk.initialWeightedSurfaceTemperature);
        world::accumulate(weightedLiquidFractionSum, chunk.initialWeightedLiquidFraction);
        world::accumulate(weightedBareAlbedoSum, chunk.weightedBareBondAlbedo);
    }
    merged.totalSolidAngle = world::combined(solidAngleSum);
    merged.totalMantleMassKilograms = world::combined(mantleMassSum);
    merged.totalBasaltMassKilograms = world::combined(basaltMassSum);
    merged.totalFelsicMassKilograms = world::combined(felsicMassSum);
    merged.totalInsolationSolidAngle = world::combined(insolationSolidAngleSum);
    merged.totalSpatialSurfaceWaterMassKilograms = world::combined(surfaceWaterMassSum);
    merged.initialWeightedSurfaceTemperature = world::combined(weightedSurfaceTemperatureSum);
    merged.initialWeightedLiquidFraction = world::combined(weightedLiquidFractionSum);
    merged.weightedBareBondAlbedo = world::combined(weightedBareAlbedoSum);
    return merged;
}

} // namespace derivean::simulation::columnThermal::detail
