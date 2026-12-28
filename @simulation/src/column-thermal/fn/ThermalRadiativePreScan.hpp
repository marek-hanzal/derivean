#pragma once

#include "column-hydrosphere/fn/ComputeColumnSurfaceBondAlbedo.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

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

    planetColumns::dispatchDeterministicChunks(
        count, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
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

            for (std::size_t cellIndex = beginIndex; cellIndex < endIndex; ++cellIndex) {
                const std::uint32_t columnIndex = static_cast<std::uint32_t>(cellIndex);
                const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
                const double lithosphereMeters = columns.lithosphereThicknessMeters[columnIndex];
                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                minimumSurfaceTemperature = std::min(minimumSurfaceTemperature, surfaceTemperature);
                maximumSurfaceTemperature = std::max(maximumSurfaceTemperature, surfaceTemperature);
                if (lithosphereMeters < 2000.0 || planetColumns::hasSurfaceAccessiblePercolatingMelt(
                                                      surfaceTemperature, liquidFraction, lithosphereMeters)) {
                    ++thinLidCount;
                }
                const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                    surfaceTemperature, liquidFraction, lithosphereMeters);
                if (surfaceAccessibleLiquidFraction > 0.0 ||
                    surfaceTemperature > planetColumns::basaltSolidusTemperatureKelvin) {
                    hasMoltenSurface = 1U;
                }
                if (planetColumns::hasSurfaceAccessibleFluidLidMelt(surfaceTemperature, liquidFraction,
                                                                    lithosphereMeters)) {
                    ++activeFluidLidCount;
                }
                const double columnBareAlbedo =
                    columnHydrosphere::computeColumnSurfaceBondAlbedoAtIndex(columns, columnIndex);
                const double solidAngle = grid.cellSolidAnglesSteradians[columnIndex];
                const double insolationWeight =
                    solidAngle * (latitudeFactorData == nullptr ? 1.0 : latitudeFactorData[columnIndex]);
                world::accumulate(solidAngleSum, solidAngle);
                world::accumulate(mantleMassSum, std::max(0.0, columns.mantleMassKilograms[columnIndex]));
                world::accumulate(basaltMassSum, std::max(0.0, columns.basaltMassKilograms[columnIndex]));
                world::accumulate(felsicMassSum, std::max(0.0, columns.felsicMassKilograms[columnIndex]));
                world::accumulate(insolationSolidAngleSum, insolationWeight);
                if (columns.waterMassKilograms[columnIndex] > 0.0) {
                    world::accumulate(surfaceWaterMassSum, columns.waterMassKilograms[columnIndex]);
                }
                world::accumulate(weightedSurfaceTemperatureSum, solidAngle * surfaceTemperature);
                world::accumulate(weightedLiquidFractionSum, solidAngle * liquidFraction);
                world::accumulate(weightedBareAlbedoSum, insolationWeight * columnBareAlbedo);
            }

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
