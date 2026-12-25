#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"

#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/CrustalLithologyTransferHelpers.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::columnAtmosphere {
namespace {

void depositSpatialCarbonateMass(planetColumns::PlanetColumns& columns, double massToDepositKilograms,
                                 std::vector<double>& weights, std::size_t chunkSize,
                                 core::WorkQueue* workQueue) noexcept {
    if (!(massToDepositKilograms > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    weights.assign(cellCount, 0.0);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkWeightSums(chunkCount, 0.0);
    planetColumns::DeterministicChunkBuffer<std::size_t> chunkLastPositive(chunkCount, cellCount);
    double* chunkWeightPointer = chunkWeightSums.data();
    std::size_t* chunkLastPointer = chunkLastPositive.data();

    double totalWeight = 0.0;
    std::size_t lastPositive = cellCount;
    for (int tier = 0; tier < 3 && (!(totalWeight > 0.0) || lastPositive >= cellCount); ++tier) {
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localWeightSum{};
                std::size_t localLast = cellCount;
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double area = std::max(grid.cellAreasSquareMeters[index], 1.0);
                    const double weight = detail::evaluateCarbonateDepositionWeight(columns, index, area, tier);
                    weights[index] = weight;
                    if (weight > 0.0) {
                        world::accumulate(localWeightSum, weight);
                        localLast = index;
                    }
                }
                chunkWeightPointer[chunkIndex] = world::combined(localWeightSum);
                chunkLastPointer[chunkIndex] = localLast;
            });
        totalWeight = planetColumns::sumDeterministicChunkTotals(chunkWeightSums.span());
        lastPositive = cellCount;
        for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
            if (chunkLastPointer[chunkIndex] < cellCount) {
                lastPositive = chunkLastPointer[chunkIndex];
            }
        }
    }
    if (!(totalWeight > 0.0) || lastPositive >= cellCount) {
        return;
    }

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localDeposited{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (index == lastPositive || !(weights[index] > 0.0)) {
                    continue;
                }
                const double share = massToDepositKilograms * (weights[index] / totalWeight);
                const double existingSediment = planetColumns::computeColumnSedimentMassKilograms(columns, index);
                columns.crustCarbonateCarbonDioxideMassKilograms[index] += share;
                planetColumns::blendColumnSedimentLithification(
                    columns, index, existingSediment, planetColumns::computeStoichiometricCarbonateMassKilograms(share),
                    0.0);
                world::accumulate(localDeposited, share);
            }
            chunkWeightPointer[chunkIndex] = world::combined(localDeposited);
        });
    const double remainder =
        std::max(0.0, massToDepositKilograms - planetColumns::sumDeterministicChunkTotals(chunkWeightSums.span()));
    const double existingLastSediment = planetColumns::computeColumnSedimentMassKilograms(columns, lastPositive);
    columns.crustCarbonateCarbonDioxideMassKilograms[lastPositive] += remainder;
    planetColumns::blendColumnSedimentLithification(
        columns, lastPositive, existingLastSediment,
        planetColumns::computeStoichiometricCarbonateMassKilograms(remainder), 0.0);
}

void withdrawSpatialCarbonateMass(planetColumns::PlanetColumns& columns, double massToWithdrawKilograms,
                                  bool preferSubduction, bool preferThermal, std::vector<double>& weights,
                                  std::size_t chunkSize, core::WorkQueue* workQueue) noexcept {
    double remainingWithdrawal = massToWithdrawKilograms;
    if (!(remainingWithdrawal > 0.0)) {
        return;
    }
    const std::size_t cellCount = columns.columnCount();
    weights.assign(cellCount, 0.0);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSums(chunkCount, 0.0);
    double* chunkSumsPointer = chunkSums.data();

    for (int pass = 0; pass < 2 && remainingWithdrawal > 0.0; ++pass) {
        const bool usePreference = (pass == 0) && (preferSubduction || preferThermal);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localWeightSum{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double weight =
                        detail::evaluateCarbonateWithdrawalWeight(columns, index, usePreference, preferSubduction);
                    weights[index] = weight;
                    if (weight > 0.0) {
                        world::accumulate(localWeightSum, weight);
                    }
                }
                chunkSumsPointer[chunkIndex] = world::combined(localWeightSum);
            });
        const double totalWeight = planetColumns::sumDeterministicChunkTotals(chunkSums.span());
        if (!(totalWeight > 0.0)) {
            break;
        }
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                world::CompensatedSum localWithdrawn{};
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    if (!(weights[index] > 0.0)) {
                        continue;
                    }
                    const double available = columns.crustCarbonateCarbonDioxideMassKilograms[index];
                    const double removed = std::min(available, remainingWithdrawal * (weights[index] / totalWeight));
                    columns.crustCarbonateCarbonDioxideMassKilograms[index] = std::max(0.0, available - removed);
                    if (columns.crustCarbonateCarbonDioxideMassKilograms[index] == 0.0) {
                        planetColumns::clampColumnSiliciclasticSubPartition(columns, index);
                    }
                    world::accumulate(localWithdrawn, removed);
                }
                chunkSumsPointer[chunkIndex] = world::combined(localWithdrawn);
            });
        remainingWithdrawal =
            std::max(0.0, remainingWithdrawal - planetColumns::sumDeterministicChunkTotals(chunkSums.span()));
    }
}

} // namespace

void synchronizeSpatialCrustCarbonatePartition(planetColumns::PlanetColumns& columns,
                                               double weatheredCarbonDioxideMassKilograms,
                                               double subductedCarbonateRecycledMassKilograms,
                                               double thermallyDecarbonatedMassKilograms, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double targetTotal = std::max(0.0, columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms);
    const double currentSpatialTotal = detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    if (targetTotal == 0.0) {
        if (currentSpatialTotal > 0.0) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        columns.crustCarbonateCarbonDioxideMassKilograms[index] = 0.0;
                        if (!(columns.coarseSiliciclasticMassKilograms[index] > 0.0) &&
                            !(columns.fineSiliciclasticMassKilograms[index] > 0.0)) {
                            columns.sedimentLithificationFraction[index] = 0.0;
                        }
                    }
                });
        }
        return;
    }

    const double weathered = std::max(0.0, weatheredCarbonDioxideMassKilograms);
    const double subducted = std::max(0.0, subductedCarbonateRecycledMassKilograms);
    const double thermallyDecarbonated = std::max(0.0, thermallyDecarbonatedMassKilograms);
    if (weathered == 0.0 && subducted == 0.0 && thermallyDecarbonated == 0.0 &&
        std::abs(currentSpatialTotal - targetTotal) <= 1.0e-13 * std::max(targetTotal, 1.0)) {
        return;
    }

    thread_local std::vector<double> reusableWeights{};
    const double expectedPreStepTotal = std::max(0.0, targetTotal - weathered + subducted + thermallyDecarbonated);
    if (currentSpatialTotal + 1.0e-12 * std::max(expectedPreStepTotal, 1.0) < expectedPreStepTotal) {
        depositSpatialCarbonateMass(columns, expectedPreStepTotal - currentSpatialTotal, reusableWeights, chunkSize,
                                    workQueue);
    }
    if (subducted > 0.0) {
        withdrawSpatialCarbonateMass(columns, subducted, true, false, reusableWeights, chunkSize, workQueue);
    }
    if (thermallyDecarbonated > 0.0) {
        withdrawSpatialCarbonateMass(columns, thermallyDecarbonated, false, true, reusableWeights, chunkSize,
                                     workQueue);
    }
    if (weathered > 0.0) {
        depositSpatialCarbonateMass(columns, weathered, reusableWeights, chunkSize, workQueue);
    }

    struct LargestCarbonateAnchor {
        std::size_t cellIndex = 0U;
        double largestMassKilograms = -1.0;
    };

    const auto findLargestAnchor = [&]() noexcept -> LargestCarbonateAnchor {
        LargestCarbonateAnchor anchor{};
        for (std::size_t index = 0U; index < cellCount; ++index) {
            if (columns.crustCarbonateCarbonDioxideMassKilograms[index] > anchor.largestMassKilograms) {
                anchor.largestMassKilograms = columns.crustCarbonateCarbonDioxideMassKilograms[index];
                anchor.cellIndex = index;
            }
        }
        return anchor;
    };

    double residual = targetTotal - detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    LargestCarbonateAnchor anchor = findLargestAnchor();
    if (std::abs(residual) > 1.0e-12 * std::max(targetTotal, 1.0) ||
        (residual < 0.0 && -residual > anchor.largestMassKilograms)) {
        if (residual > 0.0) {
            depositSpatialCarbonateMass(columns, residual, reusableWeights, chunkSize, workQueue);
        } else {
            withdrawSpatialCarbonateMass(columns, -residual, false, false, reusableWeights, chunkSize, workQueue);
        }
        residual = targetTotal - detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
        anchor = findLargestAnchor();
    }
    if (std::abs(residual) > 0.0) {
        columns.crustCarbonateCarbonDioxideMassKilograms[anchor.cellIndex] =
            std::max(0.0, columns.crustCarbonateCarbonDioxideMassKilograms[anchor.cellIndex] + residual);
    }
}

} // namespace derivean::simulation::columnAtmosphere
