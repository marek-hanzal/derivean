// Cohesive surface crust-atmosphere thermal energy exchange helpers (287 lines): owns uniform global, arbitrary
// weighted localized, and exact per-column crust thermal energy transfer with strict positivity and 1T == NT parity.
#include "column-atmosphere/fn/ColumnAtmosphereSurfaceCoupling.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <span>
#include <vector>

namespace derivean::simulation::columnAtmosphere {
namespace {

struct WithdrawalChunkSummary {
    double activeHeatCapacity = 0.0;
    double availableEnergy = 0.0;
    double minimumAvailablePerCapacity = std::numeric_limits<double>::infinity();
};

template <typename EvaluateColumnValue>
[[nodiscard]] double sumDeterministicColumnValues(std::uint32_t cellCount, std::size_t chunkSize, double* chunkScratch,
                                                  std::size_t chunkCount, core::WorkQueue* workQueue,
                                                  EvaluateColumnValue&& evaluateValue) {
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum chunkSum{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                world::accumulate(chunkSum, evaluateValue(columnIndex));
            }
            chunkScratch[chunkIndex] = world::combined(chunkSum);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

template <typename EvaluateSignedColumnDelta>
double applyGlobalCrustEnergyDeltas(planetColumns::PlanetColumns& columns, std::size_t chunkSize, double* chunkScratch,
                                    std::size_t chunkCount, core::WorkQueue* workQueue,
                                    EvaluateSignedColumnDelta&& evaluateSignedDelta) {
    const std::uint32_t cellCount = columns.columnCount();
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum transferred{};
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double signedDelta = evaluateSignedDelta(columnIndex);
                if (signedDelta != 0.0) {
                    const double previousCrustTemperature = columns.crustTemperatureKelvin[columnIndex];
                    const double previousCrustEnergy = columns.crustInternalEnergyJoules[columnIndex];
                    double nextCrustEnergy = previousCrustEnergy + signedDelta;
                    if (std::abs(nextCrustEnergy - previousCrustEnergy) > std::abs(signedDelta)) {
                        nextCrustEnergy = std::nextafter(nextCrustEnergy, previousCrustEnergy);
                    }
                    columns.crustInternalEnergyJoules[columnIndex] = nextCrustEnergy;
                    refreshColumnCrustTemperatureAfterEnergyTransfer(columns, columnIndex, previousCrustTemperature);
                    world::accumulate(transferred, nextCrustEnergy - previousCrustEnergy);
                }
            }
            chunkScratch[chunkIndex] = world::combined(transferred);
        });
    return planetColumns::sumDeterministicChunkTotals(std::span<const double>(chunkScratch, chunkCount));
}

template <typename EvaluateColumnWeight>
double transferCrustThermalEnergyWithWeights(planetColumns::PlanetColumns& columns, double signedEnergyIntoCrustJoules,
                                             core::WorkQueue* workQueue, EvaluateColumnWeight&& evaluateColumnWeight) {
    if (!std::isfinite(signedEnergyIntoCrustJoules) || std::abs(signedEnergyIntoCrustJoules) <= 0.0) {
        return 0.0;
    }
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    double* chunkScratch = chunkScratchBuffer.data();

    if (signedEnergyIntoCrustJoules > 0.0) {
        const double totalWeight = sumDeterministicColumnValues(
            cellCount, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t columnIndex) noexcept {
                const double rawWeight = evaluateColumnWeight(columnIndex);
                return (std::isfinite(rawWeight) && rawWeight > 0.0) ? rawWeight : 0.0;
            });
        if (!(totalWeight > 0.0)) {
            return 0.0;
        }
        return applyGlobalCrustEnergyDeltas(columns, chunkSize, chunkScratch, chunkCount, workQueue,
                                            [&](std::size_t columnIndex) noexcept {
                                                const double rawWeight = evaluateColumnWeight(columnIndex);
                                                return (std::isfinite(rawWeight) && rawWeight > 0.0)
                                                           ? (signedEnergyIntoCrustJoules * (rawWeight / totalWeight))
                                                           : 0.0;
                                            });
    }

    const double requestedWithdrawal = -signedEnergyIntoCrustJoules;
    planetColumns::DeterministicChunkBuffer<WithdrawalChunkSummary> chunkSummaryBuffer(chunkCount);
    WithdrawalChunkSummary* chunkSummary = chunkSummaryBuffer.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum activeWeightSum{};
            world::CompensatedSum availableEnergySum{};
            double minimumRatio = std::numeric_limits<double>::infinity();
            for (std::size_t columnIndex = beginIndex; columnIndex < endIndex; ++columnIndex) {
                const double rawWeight = evaluateColumnWeight(columnIndex);
                if (!std::isfinite(rawWeight) || !(rawWeight > 0.0)) {
                    continue;
                }
                const ColumnCrustThermalCapacity columnCapacity =
                    computeColumnCrustThermalCapacity(columns, columnIndex);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, columnCapacity);
                world::accumulate(availableEnergySum, availableEnergy);
                if (availableEnergy > 0.0) {
                    world::accumulate(activeWeightSum, rawWeight);
                    minimumRatio = std::min(minimumRatio, availableEnergy / rawWeight);
                }
            }
            chunkSummary[chunkIndex] = WithdrawalChunkSummary{
                .activeHeatCapacity = world::combined(activeWeightSum),
                .availableEnergy = world::combined(availableEnergySum),
                .minimumAvailablePerCapacity = minimumRatio,
            };
        });

    world::CompensatedSum totalActiveWeightSum{};
    world::CompensatedSum totalAvailableEnergySum{};
    double globalMinimumRatio = std::numeric_limits<double>::infinity();
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        world::accumulate(totalActiveWeightSum, chunkSummary[chunkIndex].activeHeatCapacity);
        world::accumulate(totalAvailableEnergySum, chunkSummary[chunkIndex].availableEnergy);
        globalMinimumRatio = std::min(globalMinimumRatio, chunkSummary[chunkIndex].minimumAvailablePerCapacity);
    }
    const double totalActiveWeight = world::combined(totalActiveWeightSum);
    const double totalAvailableEnergy = world::combined(totalAvailableEnergySum);
    if (!(totalActiveWeight > 0.0) || !(totalAvailableEnergy > 0.0)) {
        return 0.0;
    }

    if (requestedWithdrawal >= totalAvailableEnergy) {
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t columnIndex) noexcept {
                const double rawWeight = evaluateColumnWeight(columnIndex);
                if (!std::isfinite(rawWeight) || !(rawWeight > 0.0)) {
                    return 0.0;
                }
                const ColumnCrustThermalCapacity columnCapacity =
                    computeColumnCrustThermalCapacity(columns, columnIndex);
                return -computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, columnCapacity);
            });
    }

    if ((requestedWithdrawal / totalActiveWeight) <= globalMinimumRatio * (1.0 - 1.0e-12)) {
        return applyGlobalCrustEnergyDeltas(
            columns, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t columnIndex) noexcept {
                const double rawWeight = evaluateColumnWeight(columnIndex);
                if (!std::isfinite(rawWeight) || !(rawWeight > 0.0)) {
                    return 0.0;
                }
                const ColumnCrustThermalCapacity columnCapacity =
                    computeColumnCrustThermalCapacity(columns, columnIndex);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, columnCapacity);
                if (!(availableEnergy > 0.0)) {
                    return 0.0;
                }
                const double share = rawWeight / totalActiveWeight;
                return -std::clamp(requestedWithdrawal * share, 0.0, availableEnergy);
            });
    }

    // Water-filling remainder redistribution when one or more cold columns clamp at their CMB internal energy floor.
    scratchMemory::ScopedPooledVector<double> columnWithdrawnEnergyScratch(cellCount);
    auto& columnWithdrawnEnergyVector = columnWithdrawnEnergyScratch.get();
    columnWithdrawnEnergyVector.assign(cellCount, 0.0);
    double* const columnWithdrawnEnergy = columnWithdrawnEnergyVector.data();
    double remainingWithdrawal = requestedWithdrawal;
    for (int redistributionPass = 0; redistributionPass < 32; ++redistributionPass) {
        if (!(remainingWithdrawal > 1.0e-15 * requestedWithdrawal)) {
            break;
        }
        const double passActiveWeight = sumDeterministicColumnValues(
            cellCount, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t columnIndex) noexcept {
                const double rawWeight = evaluateColumnWeight(columnIndex);
                if (!std::isfinite(rawWeight) || !(rawWeight > 0.0)) {
                    return 0.0;
                }
                const ColumnCrustThermalCapacity columnCapacity =
                    computeColumnCrustThermalCapacity(columns, columnIndex);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, columnCapacity);
                return (availableEnergy - columnWithdrawnEnergy[columnIndex] > 1.0e-15 * std::max(availableEnergy, 1.0))
                           ? rawWeight
                           : 0.0;
            });
        if (!(passActiveWeight > 0.0)) {
            break;
        }
        const double totalPassTaken = sumDeterministicColumnValues(
            cellCount, chunkSize, chunkScratch, chunkCount, workQueue, [&](std::size_t columnIndex) noexcept {
                const double rawWeight = evaluateColumnWeight(columnIndex);
                if (!std::isfinite(rawWeight) || !(rawWeight > 0.0)) {
                    return 0.0;
                }
                const ColumnCrustThermalCapacity columnCapacity =
                    computeColumnCrustThermalCapacity(columns, columnIndex);
                const double availableEnergy =
                    computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, columnCapacity);
                const double remainingAvailable = std::max(0.0, availableEnergy - columnWithdrawnEnergy[columnIndex]);
                if (!(remainingAvailable > 1.0e-15 * std::max(availableEnergy, 1.0))) {
                    return 0.0;
                }
                const double desiredTake = remainingWithdrawal * (rawWeight / passActiveWeight);
                const double actualTake = std::min(desiredTake, remainingAvailable);
                columnWithdrawnEnergy[columnIndex] += actualTake;
                return actualTake;
            });
        if (!(totalPassTaken > 0.0)) {
            break;
        }
        remainingWithdrawal = std::max(0.0, remainingWithdrawal - totalPassTaken);
    }

    return applyGlobalCrustEnergyDeltas(columns, chunkSize, chunkScratch, chunkCount, workQueue,
                                        [&](std::size_t columnIndex) noexcept {
                                            return -columnWithdrawnEnergy[columnIndex];
                                        });
}

} // namespace

double transferGlobalCrustThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoCrustJoules,
                                        core::WorkQueue* workQueue) {
    return transferCrustThermalEnergyWithWeights(
        columns, signedEnergyIntoCrustJoules, workQueue, [&](std::size_t columnIndex) noexcept {
            return computeColumnCrustThermalCapacity(columns, columnIndex).heatCapacityJoulesPerKelvin;
        });
}

double transferWeightedCrustThermalEnergy(planetColumns::PlanetColumns& columns, double signedEnergyIntoCrustJoules,
                                          std::span<const double> columnWeights, core::WorkQueue* workQueue) {
    if (columnWeights.size() != columns.columnCount()) {
        return 0.0;
    }
    return transferCrustThermalEnergyWithWeights(columns, signedEnergyIntoCrustJoules, workQueue,
                                                 [&](std::size_t columnIndex) noexcept {
                                                     return columnWeights[columnIndex];
                                                 });
}

double transferLocalColumnCrustThermalEnergy(planetColumns::PlanetColumns& columns,
                                             std::span<const double> desiredEnergyIntoColumnJoules,
                                             core::WorkQueue* workQueue) {
    const std::uint32_t cellCount = columns.columnCount();
    if (cellCount == 0U || desiredEnergyIntoColumnJoules.size() != cellCount) {
        return 0.0;
    }
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkScratchBuffer(chunkCount, 0.0);
    return applyGlobalCrustEnergyDeltas(
        columns, chunkSize, chunkScratchBuffer.data(), chunkCount, workQueue, [&](std::size_t columnIndex) noexcept {
            const double desired = desiredEnergyIntoColumnJoules[columnIndex];
            if (!std::isfinite(desired) || desired == 0.0) {
                return 0.0;
            }
            if (desired > 0.0) {
                const ColumnCrustThermalCapacity capacity = computeColumnCrustThermalCapacity(columns, columnIndex);
                return capacity.heatCapacityJoulesPerKelvin > 0.0 ? desired : 0.0;
            }
            const ColumnCrustThermalCapacity capacity = computeColumnCrustThermalCapacity(columns, columnIndex);
            const double availableWithdrawal =
                computeAvailableColumnCrustWithdrawalJoules(columns, columnIndex, capacity);
            return -std::min(-desired, availableWithdrawal);
        });
}

} // namespace derivean::simulation::columnAtmosphere
