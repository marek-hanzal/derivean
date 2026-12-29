#include "planet-columns/fn/PlanetColumnBalance.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/PlanetColumnBalanceInternal.hpp"
#include "planet-columns/schema/ChunkBalanceTotals.hpp"
#include "planet-columns/schema/CompensatedBalanceAccumulator.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <format>
#include <utility>

namespace derivean::simulation::planetColumns {
namespace {

template <bool ValidateColumns>
void accumulatePlanetColumnBalanceChunks(const PlanetColumns& columns, std::size_t cellCount, std::size_t chunkSize,
                                         ChunkBalanceTotals* chunkTotals, core::WorkQueue* workQueue) {
    const auto& solidAngles = columns.grid->cellSolidAnglesSteradians;
    const auto& cellAreas = columns.grid->cellAreasSquareMeters;
    dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            CompensatedBalanceAccumulator accumulator{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if constexpr (ValidateColumns) {
                    if (!detail::isValidColumnAtIndex(columns, columnIndex)) {
                        chunkTotals[chunkIndex].firstFailedColumn = columnIndex;
                        return;
                    }
                }
                world::accumulate(accumulator.mantleMass, columns.mantleMassKilograms[columnIndex]);
                world::accumulate(accumulator.basaltMass, columns.basaltMassKilograms[columnIndex]);
                world::accumulate(accumulator.felsicMass, columns.felsicMassKilograms[columnIndex]);
                world::accumulate(accumulator.surfaceIronMass, columns.surfaceIronMassKilograms[columnIndex]);
                world::accumulate(accumulator.crustalPoreFluidMass, columns.crustalPoreFluidMassKilograms[columnIndex]);
                const double cellArea = std::max(cellAreas[columnIndex], 0.0);
                const std::uint32_t activeCount =
                    std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[columnIndex]),
                             static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
                double columnEvaporitePerArea = 0.0;
                double columnCarbonateSolutePerArea = 0.0;
                double columnSilicaSolutePerArea = 0.0;
                double columnHaliteSolutePerArea = 0.0;
                for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                    const auto& layer = columns.stratigraphy.layers[unitIndex];
                    columnEvaporitePerArea += layer.evaporiteMassPerAreaKilogramsPerSquareMeter[columnIndex];
                    columnCarbonateSolutePerArea +=
                        layer.dissolvedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
                    columnSilicaSolutePerArea +=
                        layer.dissolvedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
                    columnHaliteSolutePerArea +=
                        layer.dissolvedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter[columnIndex];
                }
                world::accumulate(accumulator.spatialEvaporiteMass, columnEvaporitePerArea * cellArea);
                world::accumulate(accumulator.crustalPoreCarbonateSoluteMass, columnCarbonateSolutePerArea * cellArea);
                world::accumulate(accumulator.crustalPoreSilicaAndIronSoluteMass, columnSilicaSolutePerArea * cellArea);
                world::accumulate(accumulator.crustalPoreHaliteSoluteMass, columnHaliteSolutePerArea * cellArea);
                const double solidAngle = solidAngles[columnIndex];
                const double columnWaterMass = columns.waterMassKilograms[columnIndex];
                const double columnIceMass = columns.surfaceIceMassKilograms[columnIndex];
                world::accumulate(accumulator.waterMass, columnWaterMass);
                world::accumulate(accumulator.surfaceIceMass, columnIceMass);
                if (!(columnWaterMass > 0.0) && columnIceMass > 0.0) {
                    world::accumulate(accumulator.continentalIceMass, columnIceMass);
                }
                world::accumulate(accumulator.spatialCrustCarbonateMass,
                                  columns.crustCarbonateCarbonDioxideMassKilograms[columnIndex]);
                world::accumulate(accumulator.spatialVegetationCarbonMass,
                                  columns.vegetationCarbonMassKilograms[columnIndex]);
                if (columnWaterMass > 0.0) {
                    world::accumulate(accumulator.weightedSeaIceSolidAngle,
                                      solidAngle * columns.surfaceIceFraction[columnIndex]);
                }
                world::accumulate(accumulator.mantleEnergy, columns.mantleInternalEnergyJoules[columnIndex]);
                world::accumulate(accumulator.crustEnergy, columns.crustInternalEnergyJoules[columnIndex]);
                world::accumulate(accumulator.totalAbsoluteBasalHeatPowerWatts,
                                  cellArea * std::abs(columns.basalHeatFluxWattsPerSquareMeter[columnIndex]));
                world::accumulate(accumulator.totalNetSurfaceHeatPowerWatts,
                                  cellArea * columns.surfaceHeatFluxWattsPerSquareMeter[columnIndex]);
                accumulator.maximumCrustAgeSeconds =
                    std::max(accumulator.maximumCrustAgeSeconds, columns.crustAgeSeconds[columnIndex]);

                const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
                const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
                const double elevation = columns.elevationMeters[columnIndex];
                world::accumulate(accumulator.weightedSurfaceTemperature, solidAngle * surfaceTemperature);
                world::accumulate(accumulator.weightedMantleTemperature, solidAngle * mantleTemperature);
                world::accumulate(accumulator.solidAngleSum, solidAngle);

                accumulator.minimumSurfaceTemperature =
                    std::min(accumulator.minimumSurfaceTemperature, surfaceTemperature);
                accumulator.maximumSurfaceTemperature =
                    std::max(accumulator.maximumSurfaceTemperature, surfaceTemperature);
                accumulator.minimumElevation = std::min(accumulator.minimumElevation, elevation);
                accumulator.maximumElevation = std::max(accumulator.maximumElevation, elevation);
            }
            chunkTotals[chunkIndex] = detail::combineChunkBalanceTotals(accumulator, cellCount);
        });
}

} // namespace

PlanetColumnBalance computePlanetColumnBalance(const PlanetColumns& columns, core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        PlanetColumnBalance balance{};
        detail::populatePlanetColumnBalanceGlobalLedgers(columns, balance);
        balance.totalMassKilograms = balance.coreMassKilograms;
        balance.totalInternalEnergyJoules = balance.coreInternalEnergyJoules;
        return balance;
    }

    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<ChunkBalanceTotals> chunkTotalsBuffer(chunkCount);
    accumulatePlanetColumnBalanceChunks<false>(columns, cellCount, chunkSize, chunkTotalsBuffer.data(), workQueue);
    return detail::finalizePlanetColumnBalanceFromChunks(columns, chunkTotalsBuffer.data(), chunkCount);
}

std::expected<PlanetColumnBalance, std::string> validateAndComputePlanetColumnBalance(const PlanetColumns& columns,
                                                                                      core::WorkQueue* workQueue) {
    if (auto validScalars = detail::validatePlanetColumnsScalarsAndLedgers(columns, workQueue); !validScalars) {
        return std::unexpected(std::move(validScalars.error()));
    }
    const std::size_t cellCount = columns.grid->totalCellCount;
    const std::size_t chunkSize = chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = computeDeterministicChunkCount(cellCount, chunkSize);
    DeterministicChunkBuffer<ChunkBalanceTotals> chunkTotalsBuffer(chunkCount);
    // Fused single-pass validation + compensated balance accumulation cuts verification memory bandwidth in half.
    accumulatePlanetColumnBalanceChunks<true>(columns, cellCount, chunkSize, chunkTotalsBuffer.data(), workQueue);
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        if (chunkTotalsBuffer[chunkIndex].firstFailedColumn < cellCount) {
            return std::unexpected(std::format("PlanetColumns validation failed at column {}",
                                               chunkTotalsBuffer[chunkIndex].firstFailedColumn));
        }
    }
    return detail::finalizePlanetColumnBalanceFromChunks(columns, chunkTotalsBuffer.data(), chunkCount);
}

} // namespace derivean::simulation::planetColumns
