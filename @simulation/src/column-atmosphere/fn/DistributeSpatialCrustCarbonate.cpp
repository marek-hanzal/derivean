// Cohesive spatial crustal carbonate partition synchronizer (338 lines): tiered shelf/pelagic/biogenic deposition onto
// authoritative ColumnStratigraphy (with subaqueous pore-space saturation), multi-tier water-filling withdrawal, and
// exact machine-precision closure with atmosphere.crustCarbonateCarbonDioxideMassKilograms.
#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"

#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::simulation::columnAtmosphere {
namespace {

inline void applyCarbonateDepositToCell(planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                        double addedCarbonateKilograms, double biogenicFraction) noexcept {
    if (!(addedCarbonateKilograms > 0.0)) {
        return;
    }
    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double inverseArea = 1.0 / cellArea;
    const double unfrozenWaterMass =
        std::max(0.0, columns.waterMassKilograms[cellIndex] - columns.surfaceIceMassKilograms[cellIndex]);
    const double carbonatePerArea = addedCarbonateKilograms * inverseArea;
    const double solidCarbonateThicknessMeters =
        (carbonatePerArea * columnStratigraphy::stoichiometricCarbonateMassPerCarbonDioxideMass) /
        columnStratigraphy::carbonateGrainDensityKilogramsPerCubicMeter;
    columnStratigraphy::StratigraphicDepositionRequest request{};
    request.carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter = carbonatePerArea;
    request.initialPorosityFraction = columnStratigraphy::computeSelfCompactedDepositionalPorosityFraction(
        columnStratigraphy::carbonateInitialPorosityFraction, columnStratigraphy::carbonateCompactionDecayPerMeter,
        solidCarbonateThicknessMeters);
    request.initialCementationFraction = 0.0F;
    request.subaqueousDeposition = (unfrozenWaterMass > 0.0);
    request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = unfrozenWaterMass * inverseArea;
    const double withdrawnWaterPerArea =
        columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, cellIndex, request);
    if (withdrawnWaterPerArea > 0.0) {
        planetColumns::withdrawUnfrozenSurfaceWaterForPoreSaturation(columns, cellIndex,
                                                                     withdrawnWaterPerArea * cellArea);
    }
    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, cellIndex);
    const double addedBiogenic = addedCarbonateKilograms * std::clamp(biogenicFraction, 0.0, 1.0);
    if (addedBiogenic > 0.0 && cellIndex < columns.biogenicCarbonateCarbonDioxideMassKilograms.size()) {
        columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] =
            std::min(columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex],
                     columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] + addedBiogenic);
    }
}

void depositSpatialCarbonateMass(planetColumns::PlanetColumns& columns, double massToDepositKilograms,
                                 std::vector<double>& weights, std::vector<double>& biogenicFractions,
                                 std::size_t chunkSize, core::WorkQueue* workQueue) {
    if (!(massToDepositKilograms > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    weights.assign(cellCount, 0.0);
    biogenicFractions.assign(cellCount, 0.0);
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
                    const auto sample = detail::evaluateCarbonateDepositionWeights(columns, index, area, tier);
                    weights[index] = sample.totalWeight;
                    biogenicFractions[index] = sample.biogenicFraction;
                    if (sample.totalWeight > 0.0) {
                        world::accumulate(localWeightSum, sample.totalWeight);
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

    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localDeposited{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                if (index == lastPositive || !(weights[index] > 0.0)) {
                    continue;
                }
                const double share = massToDepositKilograms * (weights[index] / totalWeight);
                applyCarbonateDepositToCell(columns, index, share, biogenicFractions[index]);
                world::accumulate(localDeposited, share);
            }
            chunkWeightPointer[chunkIndex] = world::combined(localDeposited);
        });
    const double remainder =
        std::max(0.0, massToDepositKilograms - planetColumns::sumDeterministicChunkTotals(chunkWeightSums.span()));
    applyCarbonateDepositToCell(columns, lastPositive, remainder, biogenicFractions[lastPositive]);
}

void withdrawSpatialCarbonateMass(planetColumns::PlanetColumns& columns, double massToWithdrawKilograms,
                                  bool preferSubduction, bool preferThermal, std::vector<double>& weights,
                                  std::size_t chunkSize, core::WorkQueue* workQueue) {
    double remainingWithdrawal = massToWithdrawKilograms;
    if (!(remainingWithdrawal > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    weights.assign(cellCount, 0.0);
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkSums(chunkCount, 0.0);
    double* chunkSumsPointer = chunkSums.data();

    const int maximumTier = (preferSubduction || preferThermal) ? 3 : 1;
    for (int tier = 0; tier < maximumTier && remainingWithdrawal > 1.0e-14 * massToWithdrawKilograms; ++tier) {
        for (int iteration = 0; iteration < 6 && remainingWithdrawal > 1.0e-14 * massToWithdrawKilograms; ++iteration) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localWeightSum{};
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        const double weight = detail::evaluateCarbonateWithdrawalWeight(
                            columns, index, tier, preferSubduction, preferThermal);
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
            planetColumns::DeterministicChunkBuffer<double> chunkRunoffSeepage(chunkCount, 0.0);
            double* chunkRunoffPointer = chunkRunoffSeepage.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localWithdrawn{};
                    world::CompensatedSum localRunoff{};
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        if (!(weights[index] > 0.0)) {
                            continue;
                        }
                        const double available = columns.crustCarbonateCarbonDioxideMassKilograms[index];
                        const double removed =
                            std::min(available, remainingWithdrawal * (weights[index] / totalWeight));
                        if (!(removed > 0.0)) {
                            continue;
                        }
                        const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                        const double liberatedFluidPerArea =
                            columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                                columns.stratigraphy, index, 0.0, 0.0, 0.0, 0.0, removed / cellArea, 0.0, 0.0, false);
                        if (liberatedFluidPerArea > 0.0) {
                            const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                columns, index, liberatedFluidPerArea * cellArea);
                            if (runoff > 0.0) {
                                world::accumulate(localRunoff, runoff);
                            }
                        }
                        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, index);
                        planetColumns::scaleBiogenicCarbonateProportionally(columns, index, available);
                        world::accumulate(
                            localWithdrawn,
                            std::max(0.0, available - columns.crustCarbonateCarbonDioxideMassKilograms[index]));
                    }
                    chunkSumsPointer[chunkIndex] = world::combined(localWithdrawn);
                    chunkRunoffPointer[chunkIndex] = world::combined(localRunoff);
                });
            const double totalRunoff = planetColumns::sumDeterministicChunkTotals(chunkRunoffSeepage.span());
            if (totalRunoff > 0.0) {
                columns.atmosphere.condensedSurfaceWaterMassKilograms += totalRunoff;
            }
            const double withdrawnThisIteration = planetColumns::sumDeterministicChunkTotals(chunkSums.span());
            if (!(withdrawnThisIteration > 0.0)) {
                break;
            }
            remainingWithdrawal = std::max(0.0, remainingWithdrawal - withdrawnThisIteration);
        }
    }
}

} // namespace

void synchronizeSpatialCrustCarbonatePartition(planetColumns::PlanetColumns& columns,
                                               double weatheredCarbonDioxideMassKilograms,
                                               double subductedCarbonateRecycledMassKilograms,
                                               double thermallyDecarbonatedMassKilograms, core::WorkQueue* workQueue,
                                               double neutralWithdrawnCarbonateMassKilograms) {
    if (!columns.grid || columns.columnCount() == 0U) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkSize = planetColumns::chooseDeterministicColumnChunkSize(cellCount);
    const double targetTotal = std::max(0.0, columns.atmosphere.crustCarbonateCarbonDioxideMassKilograms);
    const double currentSpatialTotal = detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    if (targetTotal == 0.0) {
        if (currentSpatialTotal > 0.0) {
            const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
            planetColumns::DeterministicChunkBuffer<double> chunkRunoffSeepage(chunkCount, 0.0);
            double* chunkRunoffPointer = chunkRunoffSeepage.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localRunoff{};
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        if (!(columns.crustCarbonateCarbonDioxideMassKilograms[index] > 0.0)) {
                            continue;
                        }
                        const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                        const double liberatedFluidPerArea =
                            columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                                columns.stratigraphy, index, 0.0, 0.0, 0.0, 0.0,
                                columns.crustCarbonateCarbonDioxideMassKilograms[index] / cellArea, 0.0, 0.0, false);
                        if (liberatedFluidPerArea > 0.0) {
                            const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                columns, index, liberatedFluidPerArea * cellArea);
                            if (runoff > 0.0) {
                                world::accumulate(localRunoff, runoff);
                            }
                        }
                        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, index);
                        planetColumns::clampBiogenicCarbonateToCrustCarbonate(columns, index);
                    }
                    chunkRunoffPointer[chunkIndex] = world::combined(localRunoff);
                });
            const double totalRunoff = planetColumns::sumDeterministicChunkTotals(chunkRunoffSeepage.span());
            if (totalRunoff > 0.0) {
                columns.atmosphere.condensedSurfaceWaterMassKilograms += totalRunoff;
            }
        }
        return;
    }

    const double weathered = std::max(0.0, weatheredCarbonDioxideMassKilograms);
    const double subducted = std::max(0.0, subductedCarbonateRecycledMassKilograms);
    const double thermallyDecarbonated = std::max(0.0, thermallyDecarbonatedMassKilograms);
    const double neutralWithdrawn = std::max(0.0, neutralWithdrawnCarbonateMassKilograms);
    if (weathered == 0.0 && subducted == 0.0 && thermallyDecarbonated == 0.0 && neutralWithdrawn == 0.0 &&
        std::abs(currentSpatialTotal - targetTotal) <= 1.0e-13 * std::max(targetTotal, 1.0)) {
        return;
    }

    thread_local std::vector<double> reusableWeights{};
    thread_local std::vector<double> reusableBiogenicFractions{};
    const double expectedPreStepTotal =
        std::max(0.0, targetTotal - weathered + subducted + thermallyDecarbonated + neutralWithdrawn);
    if (currentSpatialTotal + 1.0e-12 * std::max(expectedPreStepTotal, 1.0) < expectedPreStepTotal) {
        depositSpatialCarbonateMass(columns, expectedPreStepTotal - currentSpatialTotal, reusableWeights,
                                    reusableBiogenicFractions, chunkSize, workQueue);
    }
    if (subducted > 0.0) {
        withdrawSpatialCarbonateMass(columns, subducted, true, false, reusableWeights, chunkSize, workQueue);
    }
    if (thermallyDecarbonated > 0.0) {
        withdrawSpatialCarbonateMass(columns, thermallyDecarbonated, false, true, reusableWeights, chunkSize,
                                     workQueue);
    }
    if (neutralWithdrawn > 0.0) {
        withdrawSpatialCarbonateMass(columns, neutralWithdrawn, false, false, reusableWeights, chunkSize, workQueue);
    }
    if (weathered > 0.0) {
        depositSpatialCarbonateMass(columns, weathered, reusableWeights, reusableBiogenicFractions, chunkSize,
                                    workQueue);
    }

    double postStepTotal = detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    const double residual = targetTotal - postStepTotal;
    if (std::abs(residual) > 1.0e-12 * std::max(targetTotal, 1.0)) {
        if (residual > 0.0) {
            depositSpatialCarbonateMass(columns, residual, reusableWeights, reusableBiogenicFractions, chunkSize,
                                        workQueue);
        } else {
            withdrawSpatialCarbonateMass(columns, -residual, subducted > 0.0, thermallyDecarbonated > 0.0,
                                         reusableWeights, chunkSize, workQueue);
        }
        postStepTotal = detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    }
    if (postStepTotal > 0.0 && std::abs(targetTotal - postStepTotal) > 0.0) {
        const double normalizationScale = targetTotal / postStepTotal;
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                for (std::size_t index = beginIndex; index < endIndex; ++index) {
                    const double previousMass = columns.crustCarbonateCarbonDioxideMassKilograms[index];
                    if (!(previousMass > 0.0)) {
                        continue;
                    }
                    const std::uint32_t activeCount =
                        std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[index]),
                                 static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
                    for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                        columns.stratigraphy.layers[unitIndex]
                            .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[index] *= normalizationScale;
                    }
                    planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, index);
                    planetColumns::scaleBiogenicCarbonateProportionally(columns, index, previousMass);
                }
            });
    } else if (postStepTotal == 0.0 && targetTotal > 0.0) {
        depositSpatialCarbonateMass(columns, targetTotal, reusableWeights, reusableBiogenicFractions, chunkSize,
                                    workQueue);
    }
}

} // namespace derivean::simulation::columnAtmosphere
