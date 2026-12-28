#pragma once

#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

inline void removeColumnCarbonateMassAndTrackPoreRunoff(planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                                        double cellAreaSquareMeters, double removedCarbonateKilograms,
                                                        world::CompensatedSum& localRunoff) noexcept {
    const double liberatedFluidPerArea = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
        columns.stratigraphy, cellIndex, 0.0, 0.0, 0.0, 0.0, removedCarbonateKilograms / cellAreaSquareMeters, 0.0, 0.0,
        false);
    if (liberatedFluidPerArea > 0.0) {
        const double runoff = planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
            columns, cellIndex, liberatedFluidPerArea * cellAreaSquareMeters);
        if (runoff > 0.0) {
            world::accumulate(localRunoff, runoff);
        }
    }
}

inline void withdrawSpatialCarbonateMass(planetColumns::PlanetColumns& columns, double massToWithdrawKilograms,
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
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);

    const int maximumTier = (preferSubduction || preferThermal) ? 3 : 1;
    for (int tier = 0; tier < maximumTier && remainingWithdrawal > 1.0e-14 * massToWithdrawKilograms; ++tier) {
        for (int iteration = 0; iteration < 6 && remainingWithdrawal > 1.0e-14 * massToWithdrawKilograms; ++iteration) {
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    world::CompensatedSum localWeightSum{};
                    for (std::size_t index = beginIndex; index < endIndex; ++index) {
                        const double weight =
                            evaluateCarbonateWithdrawalWeight(columns, index, tier, preferSubduction, preferThermal);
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
                    constexpr std::size_t tileColumnCount = 64U;
                    std::array<double, tileColumnCount> blockAvailable{};
                    for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                        const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                        const std::size_t blockCount = blockEnd - blockBegin;
                        std::uint64_t mutatedMask = 0ULL;
                        for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                            const std::size_t index = blockBegin + offset;
                            if (!(weights[index] > 0.0)) {
                                continue;
                            }
                            const double available = columns.crustCarbonateCarbonDioxideMassKilograms[index];
                            const double removed =
                                std::min(available, remainingWithdrawal * (weights[index] / totalWeight));
                            if (!(removed > 0.0)) {
                                continue;
                            }
                            blockAvailable[offset] = available;
                            const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                            removeColumnCarbonateMassAndTrackPoreRunoff(columns, index, cellArea, removed, localRunoff);
                            mutatedMask |= (1ULL << offset);
                        }
                        if (mutatedMask == 0ULL) {
                            continue;
                        }
                        planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(columns.stratigraphy, blockBegin,
                                                                                   mutatedMask, sharedDerivedOutputs);
                        for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                            if ((mutatedMask & (1ULL << offset)) == 0ULL) {
                                continue;
                            }
                            const std::size_t index = blockBegin + offset;
                            const double available = blockAvailable[offset];
                            planetColumns::scaleBiogenicCarbonateProportionally(columns, index, available);
                            world::accumulate(
                                localWithdrawn,
                                std::max(0.0, available - columns.crustCarbonateCarbonDioxideMassKilograms[index]));
                        }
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

} // namespace derivean::simulation::columnAtmosphere::detail
