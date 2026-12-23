#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere {

double withdrawSpatialSurfaceWaterMassKilograms(planetColumns::PlanetColumns& columns, double requestedMassKilograms,
                                                core::WorkQueue* workQueue) {
    if (!columns.grid || !std::isfinite(requestedMassKilograms) || !(requestedMassKilograms > 0.0)) {
        return 0.0;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || columns.waterMassKilograms.size() != cellCount) {
        return 0.0;
    }

    const auto& grid = *columns.grid;
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    double* chunkScratch = chunkScratchBuffer.data();
    const bool hasIceArrays =
        columns.surfaceIceMassKilograms.size() == cellCount && columns.surfaceIceFraction.size() == cellCount;

    const double totalAvailableWaterMass = sumSpatialSurfaceWaterMassKilograms(columns, workQueue);
    if (!(totalAvailableWaterMass > 0.0)) {
        return 0.0;
    }

    if (requestedMassKilograms >= totalAvailableWaterMass) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum removedSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double available = columns.waterMassKilograms[columnIndex];
                    if (available > 0.0) {
                        world::accumulate(removedSum, available);
                        columns.waterMassKilograms[columnIndex] = 0.0;
                    }
                    if (hasIceArrays) {
                        columns.surfaceIceMassKilograms[columnIndex] = 0.0;
                        columns.surfaceIceFraction[columnIndex] = 0.0;
                    }
                }
                chunkScratch[chunkIndex] = world::combined(removedSum);
            });
        return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
    }

    std::vector<double> columnWeights(cellCount, 0.0);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum weightSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (!(columns.waterMassKilograms[columnIndex] > 0.0)) {
                    continue;
                }
                const double clampedTemperature =
                    std::clamp(columns.surfaceTemperatureKelvin[columnIndex], 110.0,
                               columnAtmosphere::waterCriticalPointTemperatureKelvin - 1.0e-3);
                const double saturationPressure =
                    columnAtmosphere::computeWaterSaturationVaporPressurePascals(clampedTemperature);
                const double weight =
                    std::max(grid.cellAreasSquareMeters[columnIndex], 1.0) * std::max(saturationPressure, 1.0e-6);
                columnWeights[columnIndex] = weight;
                world::accumulate(weightSum, weight);
            }
            chunkScratch[chunkIndex] = world::combined(weightSum);
        });

    std::vector<double> columnWithdrawn(cellCount, 0.0);
    double remainingWithdrawal = requestedMassKilograms;
    for (int redistributionPass = 0; redistributionPass < 32; ++redistributionPass) {
        if (!(remainingWithdrawal > 1.0e-15 * requestedMassKilograms)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum activeWeightSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double available = columns.waterMassKilograms[columnIndex];
                    if (available - columnWithdrawn[columnIndex] > 1.0e-15 * std::max(available, 1.0)) {
                        world::accumulate(activeWeightSum, columnWeights[columnIndex]);
                    }
                }
                chunkScratch[chunkIndex] = world::combined(activeWeightSum);
            });
        const double totalActiveWeight =
            planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
        if (!(totalActiveWeight > 0.0)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum passTakenSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double available = columns.waterMassKilograms[columnIndex];
                    const double remainingAvailable = std::max(0.0, available - columnWithdrawn[columnIndex]);
                    if (!(remainingAvailable > 1.0e-15 * std::max(available, 1.0))) {
                        continue;
                    }
                    const double desiredTake = remainingWithdrawal * (columnWeights[columnIndex] / totalActiveWeight);
                    const double actualTake = std::min(desiredTake, remainingAvailable);
                    columnWithdrawn[columnIndex] += actualTake;
                    world::accumulate(passTakenSum, actualTake);
                }
                chunkScratch[chunkIndex] = world::combined(passTakenSum);
            });
        const double totalPassTaken =
            planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
        if (!(totalPassTaken > 0.0)) {
            break;
        }
        remainingWithdrawal = std::max(0.0, remainingWithdrawal - totalPassTaken);
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum committedSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double withdrawn = columnWithdrawn[columnIndex];
                if (withdrawn > 0.0) {
                    const double previous = columns.waterMassKilograms[columnIndex];
                    const double next = std::max(0.0, previous - withdrawn);
                    columns.waterMassKilograms[columnIndex] = next;
                    if (hasIceArrays) {
                        columns.surfaceIceMassKilograms[columnIndex] =
                            std::min(columns.surfaceIceMassKilograms[columnIndex], next);
                        if (!(columns.surfaceIceMassKilograms[columnIndex] > 0.0)) {
                            columns.surfaceIceFraction[columnIndex] = 0.0;
                        }
                    }
                    world::accumulate(committedSum, previous - next);
                }
            }
            chunkScratch[chunkIndex] = world::combined(committedSum);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

} // namespace derivean::simulation::columnHydrosphere
