#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"

#include "column-atmosphere/fn/SpatialCrustCarbonateTransferPasses.hpp"
#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere {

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
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
    if (targetTotal == 0.0) {
        if (currentSpatialTotal > 0.0) {
            const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
            planetColumns::DeterministicChunkBuffer<double> chunkRunoffSeepage(chunkCount, 0.0);
            double* chunkRunoffPointer = chunkRunoffSeepage.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localRunoff{};
                    constexpr std::size_t tileColumnCount = 64U;
                    for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                        const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                        const std::size_t blockCount = blockEnd - blockBegin;
                        std::uint64_t mutatedMask = 0ULL;
                        for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                            const std::size_t index = blockBegin + offset;
                            if (!(columns.crustCarbonateCarbonDioxideMassKilograms[index] > 0.0)) {
                                continue;
                            }
                            const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                            detail::removeColumnCarbonateMassAndTrackPoreRunoff(
                                columns, index, cellArea, columns.crustCarbonateCarbonDioxideMassKilograms[index],
                                localRunoff);
                            mutatedMask |= (1ULL << offset);
                        }
                        if (mutatedMask == 0ULL) {
                            continue;
                        }
                        planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(columns.stratigraphy, blockBegin,
                                                                                   mutatedMask, sharedDerivedOutputs);
                        for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                            if ((mutatedMask & (1ULL << offset)) != 0ULL) {
                                planetColumns::clampBiogenicCarbonateToCrustCarbonate(columns, blockBegin + offset);
                            }
                        }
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
        detail::depositSpatialCarbonateMass(columns, expectedPreStepTotal - currentSpatialTotal, reusableWeights,
                                            reusableBiogenicFractions, chunkSize, workQueue);
    }
    if (subducted > 0.0) {
        detail::withdrawSpatialCarbonateMass(columns, subducted, true, false, reusableWeights, chunkSize, workQueue);
    }
    if (thermallyDecarbonated > 0.0) {
        detail::withdrawSpatialCarbonateMass(columns, thermallyDecarbonated, false, true, reusableWeights, chunkSize,
                                             workQueue);
    }
    if (neutralWithdrawn > 0.0) {
        detail::withdrawSpatialCarbonateMass(columns, neutralWithdrawn, false, false, reusableWeights, chunkSize,
                                             workQueue);
    }
    if (weathered > 0.0) {
        detail::depositSpatialCarbonateMass(columns, weathered, reusableWeights, reusableBiogenicFractions, chunkSize,
                                            workQueue);
    }

    double postStepTotal = detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    const double residual = targetTotal - postStepTotal;
    if (std::abs(residual) > 1.0e-12 * std::max(targetTotal, 1.0)) {
        if (residual > 0.0) {
            detail::depositSpatialCarbonateMass(columns, residual, reusableWeights, reusableBiogenicFractions,
                                                chunkSize, workQueue);
        } else {
            detail::withdrawSpatialCarbonateMass(columns, -residual, subducted > 0.0, thermallyDecarbonated > 0.0,
                                                 reusableWeights, chunkSize, workQueue);
        }
        postStepTotal = detail::sumSpatialCarbonateDeterministic(columns, chunkSize, workQueue);
    }
    if (postStepTotal > 0.0 && std::abs(targetTotal - postStepTotal) > 0.0) {
        const double normalizationScale = targetTotal / postStepTotal;
        const auto normalizationDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue, [&](std::size_t, std::size_t beginIndex, std::size_t endIndex) noexcept {
                constexpr std::size_t tileColumnCount = 64U;
                std::array<double, tileColumnCount> blockPreviousMass{};
                for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                    const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                    const std::size_t blockCount = blockEnd - blockBegin;
                    std::uint64_t mutatedMask = 0ULL;
                    for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                        const std::size_t index = blockBegin + offset;
                        const double previousMass = columns.crustCarbonateCarbonDioxideMassKilograms[index];
                        if (!(previousMass > 0.0)) {
                            continue;
                        }
                        blockPreviousMass[offset] = previousMass;
                        const std::uint32_t activeCount =
                            std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[index]),
                                     static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
                        for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                            columns.stratigraphy.layers[unitIndex]
                                .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[index] *= normalizationScale;
                        }
                        mutatedMask |= (1ULL << offset);
                    }
                    if (mutatedMask == 0ULL) {
                        continue;
                    }
                    planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(
                        columns.stratigraphy, blockBegin, mutatedMask, normalizationDerivedOutputs);
                    for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                        if ((mutatedMask & (1ULL << offset)) != 0ULL) {
                            planetColumns::scaleBiogenicCarbonateProportionally(columns, blockBegin + offset,
                                                                                blockPreviousMass[offset]);
                        }
                    }
                }
            });
    } else if (postStepTotal == 0.0 && targetTotal > 0.0) {
        detail::depositSpatialCarbonateMass(columns, targetTotal, reusableWeights, reusableBiogenicFractions, chunkSize,
                                            workQueue);
    }
}

} // namespace derivean::simulation::columnAtmosphere
