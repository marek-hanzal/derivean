// Cohesive spatial surface-water and grounded-ice water-filling withdrawal (256 lines): removes requested evaporative
// mass proportionally to saturation pressure across wet ocean/lake columns first, then grounded continental ice sheets.
#include "column-hydrosphere/fn/SpatialSurfaceWaterBalance.hpp"

#include "column-atmosphere/constant/ColumnAtmosphereConstants.hpp"
#include "column-atmosphere/fn/VolatileSaturationLaws.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnHydrosphere {
namespace {

template <typename ReadAvailable>
double runWeightedWaterFillingWithdrawal(const planetColumns::PlanetColumns& columns, double requestedMassKilograms,
                                         std::size_t chunkSize, std::size_t chunkCount, double* chunkScratch,
                                         core::WorkQueue* workQueue, ReadAvailable&& readAvailable,
                                         std::vector<double>& columnWeightsBuffer,
                                         std::vector<double>& columnWithdrawnOut) {
    const auto& grid = *columns.grid;
    const std::uint32_t cellCount = columns.columnCount();
    columnWithdrawnOut.assign(cellCount, 0.0);
    if (!(requestedMassKilograms > 0.0)) {
        return 0.0;
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum availableSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double available = readAvailable(columnIndex);
                if (available > 0.0) {
                    world::accumulate(availableSum, available);
                }
            }
            chunkScratch[chunkIndex] = world::combined(availableSum);
        });
    const double totalAvailable =
        planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
    if (!(totalAvailable > 0.0)) {
        return 0.0;
    }
    if (requestedMassKilograms >= totalAvailable) {
        for (std::uint32_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
            const double available = readAvailable(cellIndex);
            if (available > 0.0) {
                columnWithdrawnOut[cellIndex] = available;
            }
        }
        return totalAvailable;
    }

    columnWeightsBuffer.assign(cellCount, 0.0);
    double* const columnWeights = columnWeightsBuffer.data();
    double* const columnWithdrawn = columnWithdrawnOut.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                if (!(readAvailable(columnIndex) > 0.0)) {
                    continue;
                }
                const double clampedTemperature =
                    std::clamp(columns.surfaceTemperatureKelvin[columnIndex], 110.0,
                               columnAtmosphere::waterCriticalPointTemperatureKelvin - 1.0e-3);
                const double saturationPressure =
                    columnAtmosphere::computeWaterSaturationVaporPressurePascals(clampedTemperature);
                columnWeights[columnIndex] =
                    std::max(grid.cellAreasSquareMeters[columnIndex], 1.0) * std::max(saturationPressure, 1.0e-6);
            }
        });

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
                    const double available = readAvailable(columnIndex);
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
                    const double available = readAvailable(columnIndex);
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
            world::CompensatedSum withdrawnSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                world::accumulate(withdrawnSum, columnWithdrawn[columnIndex]);
            }
            chunkScratch[chunkIndex] = world::combined(withdrawnSum);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

} // namespace

double withdrawSpatialSurfaceWaterMassKilograms(planetColumns::PlanetColumns& columns, double requestedMassKilograms,
                                                core::WorkQueue* workQueue,
                                                std::vector<double>* withdrawnMassPerColumnOut,
                                                std::vector<double>* lostIceMassPerColumnOut) {
    const std::uint32_t cellCount = columns.columnCount();
    if (withdrawnMassPerColumnOut != nullptr) {
        withdrawnMassPerColumnOut->assign(cellCount, 0.0);
    }
    if (lostIceMassPerColumnOut != nullptr) {
        lostIceMassPerColumnOut->assign(cellCount, 0.0);
    }
    if (!columns.grid || cellCount == 0U || columns.waterMassKilograms.size() != cellCount ||
        !std::isfinite(requestedMassKilograms) || !(requestedMassKilograms > 0.0)) {
        return 0.0;
    }

    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    double* chunkScratch = chunkScratchBuffer.data();
    const bool hasIceArrays =
        columns.surfaceIceMassKilograms.size() == cellCount && columns.surfaceIceFraction.size() == cellCount;

    // Tier 1: Withdraw from wet ocean/lake columns (waterMassKilograms > 0).
    scratchMemory::ScopedPooledVector<double> columnWeightsScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> oceanWithdrawnScratch(cellCount);
    static_cast<void>(runWeightedWaterFillingWithdrawal(
        columns, requestedMassKilograms, chunkSize, chunkCount, chunkScratch, workQueue,
        [&](std::size_t columnIndex) noexcept {
            return std::max(0.0, columns.waterMassKilograms[columnIndex]);
        },
        columnWeightsScratch.get(), oceanWithdrawnScratch.get()));
    const double* const oceanWithdrawnData = oceanWithdrawnScratch.get().data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum committedSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double withdrawn = oceanWithdrawnData[columnIndex];
                if (withdrawn > 0.0) {
                    const double previous = columns.waterMassKilograms[columnIndex];
                    const double next = std::max(0.0, previous - withdrawn);
                    const double actualRemoved = previous - next;
                    columns.waterMassKilograms[columnIndex] = next;
                    if (withdrawnMassPerColumnOut != nullptr) {
                        (*withdrawnMassPerColumnOut)[columnIndex] += actualRemoved;
                    }
                    if (hasIceArrays) {
                        const double previousIce = columns.surfaceIceMassKilograms[columnIndex];
                        const double nextIce = std::min(previousIce, next);
                        columns.surfaceIceMassKilograms[columnIndex] = nextIce;
                        if (!(nextIce > 0.0)) {
                            columns.surfaceIceFraction[columnIndex] = 0.0;
                        } else if (previousIce > 0.0 && nextIce < previousIce) {
                            columns.surfaceIceFraction[columnIndex] = std::clamp(
                                columns.surfaceIceFraction[columnIndex] * (nextIce / previousIce), 1.0e-12, 1.0);
                        }
                        if (lostIceMassPerColumnOut != nullptr && previousIce > nextIce) {
                            (*lostIceMassPerColumnOut)[columnIndex] += (previousIce - nextIce);
                        }
                    }
                    world::accumulate(committedSum, actualRemoved);
                }
            }
            chunkScratch[chunkIndex] = world::combined(committedSum);
        });
    double totalCommitted = planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());

    // Tier 2: Only if wet ocean/lake water is exhausted, sublimate from grounded continental ice sheets.
    const double remainingAfterOcean = std::max(0.0, requestedMassKilograms - totalCommitted);
    if (hasIceArrays && remainingAfterOcean > 1.0e-15 * requestedMassKilograms) {
        scratchMemory::ScopedPooledVector<double> continentalIceWithdrawnScratch(cellCount);
        static_cast<void>(runWeightedWaterFillingWithdrawal(
            columns, remainingAfterOcean, chunkSize, chunkCount, chunkScratch, workQueue,
            [&](std::size_t columnIndex) noexcept {
                return (!(columns.waterMassKilograms[columnIndex] > 0.0))
                           ? std::max(0.0, columns.surfaceIceMassKilograms[columnIndex])
                           : 0.0;
            },
            columnWeightsScratch.get(), continentalIceWithdrawnScratch.get()));
        const double* const continentalIceWithdrawnData = continentalIceWithdrawnScratch.get().data();
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum committedSum{};
                for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                    const double withdrawn = continentalIceWithdrawnData[columnIndex];
                    if (withdrawn > 0.0) {
                        const double previousIce = columns.surfaceIceMassKilograms[columnIndex];
                        const double nextIce = std::max(0.0, previousIce - withdrawn);
                        const double actualRemoved = previousIce - nextIce;
                        columns.surfaceIceMassKilograms[columnIndex] = nextIce;
                        if (!(nextIce > 0.0)) {
                            columns.surfaceIceFraction[columnIndex] = 0.0;
                        } else if (previousIce > 0.0) {
                            columns.surfaceIceFraction[columnIndex] = std::clamp(
                                columns.surfaceIceFraction[columnIndex] * (nextIce / previousIce), 1.0e-12, 1.0);
                        }
                        if (withdrawnMassPerColumnOut != nullptr) {
                            (*withdrawnMassPerColumnOut)[columnIndex] += actualRemoved;
                        }
                        if (lostIceMassPerColumnOut != nullptr) {
                            (*lostIceMassPerColumnOut)[columnIndex] += actualRemoved;
                        }
                        world::accumulate(committedSum, actualRemoved);
                    }
                }
                chunkScratch[chunkIndex] = world::combined(committedSum);
            });
        totalCommitted += planetColumns::sumDeterministicChunkTotals(chunkScratchBuffer.span());
    }
    return totalCommitted;
}

} // namespace derivean::simulation::columnHydrosphere
