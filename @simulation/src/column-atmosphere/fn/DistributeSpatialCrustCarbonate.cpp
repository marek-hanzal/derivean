#include "column-atmosphere/fn/DistributeSpatialCrustCarbonate.hpp"

#include "column-atmosphere/fn/SpatialCrustCarbonateTransferPasses.hpp"
#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "column-atmosphere/fn/TransferUreyCarbonateCation.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "scratch-memory/service/ThreadLocalVectorPool.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::simulation::columnAtmosphere {
namespace {

void commitCarbonateChunkEnergyAndSurfaceExchange(
    planetColumns::PlanetColumns& columns, std::span<const double> chunkDeltaEnergy,
    std::span<const planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges) noexcept {
    const double totalDeltaEnergy = planetColumns::sumDeterministicChunkTotals(chunkDeltaEnergy);
    if (totalDeltaEnergy != 0.0) {
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules + totalDeltaEnergy);
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchanges));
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
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
    if (targetTotal == 0.0) {
        if (currentSpatialTotal > 0.0) {
            const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
            const bool routeToMantle =
                (subductedCarbonateRecycledMassKilograms > 0.0) && !(thermallyDecarbonatedMassKilograms > 0.0);
            const double safeEnthalpyPerKilogramCaO =
                detail::computeSafeCationReturnEnthalpyPerKilogram(columns, currentSpatialTotal, 300.0);
            planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
                chunkCount);
            planetColumns::DeterministicChunkBuffer<double> chunkDeltaEnergy(chunkCount, 0.0);
            auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
            double* chunkEnergyPointer = chunkDeltaEnergy.data();
            planetColumns::dispatchDeterministicChunks(
                cellCount, chunkSize, workQueue,
                [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                    planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
                    world::CompensatedSum localDeltaEnergy{};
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
                            static_cast<void>(detail::removeColumnCarbonateMassAndTrackPoreRunoff(
                                columns, index, cellArea, columns.crustCarbonateCarbonDioxideMassKilograms[index],
                                routeToMantle, safeEnthalpyPerKilogramCaO, localExchange, localDeltaEnergy));
                            mutatedMask |= (1ULL << offset);
                        }
                        if (mutatedMask == 0ULL) {
                            continue;
                        }
                        planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(columns.stratigraphy, blockBegin,
                                                                                   mutatedMask, sharedDerivedOutputs);
                        for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                            if ((mutatedMask & (1ULL << offset)) != 0ULL) {
                                const std::size_t index = blockBegin + offset;
                                planetColumns::clampBiogenicCarbonateToCrustCarbonate(columns, index);
                                if (!routeToMantle) {
                                    detail::refreshColumnCrustThermalStateAfterCationTransfer(columns, index);
                                }
                            }
                        }
                    }
                    chunkSurfacePointer[chunkIndex] = localExchange.combined();
                    chunkEnergyPointer[chunkIndex] = world::combined(localDeltaEnergy);
                });
            commitCarbonateChunkEnergyAndSurfaceExchange(columns, chunkDeltaEnergy.span(),
                                                         chunkSurfaceExchanges.span());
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

    scratchMemory::ScopedPooledVector<double> weightsScratch(cellCount);
    scratchMemory::ScopedPooledVector<double> biogenicFractionsScratch(cellCount);
    auto& reusableWeights = weightsScratch.get();
    auto& reusableBiogenicFractions = biogenicFractionsScratch.get();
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
    if (postStepTotal > 0.0 && std::abs(targetTotal - postStepTotal) > 1.0e-13 * std::max(targetTotal, 1.0)) {
        const double normalizationScale = targetTotal / postStepTotal;
        const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, chunkSize);
        const double safeEnthalpyPerKilogramCaO =
            detail::computeSafeCationReturnEnthalpyPerKilogram(columns, std::abs(targetTotal - postStepTotal), 300.0);
        planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
            chunkCount);
        planetColumns::DeterministicChunkBuffer<double> chunkDeltaEnergy(chunkCount, 0.0);
        auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
        double* chunkEnergyPointer = chunkDeltaEnergy.data();
        const auto normalizationDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
        planetColumns::dispatchDeterministicChunks(
            cellCount, chunkSize, workQueue,
            [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
                planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
                world::CompensatedSum localDeltaEnergy{};
                constexpr std::size_t tileColumnCount = 64U;
                std::array<double, tileColumnCount> blockPreviousMass{};
                std::array<double, tileColumnCount> blockDeltaCarbonate{};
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
                        const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                        const std::uint32_t activeCount =
                            std::min(static_cast<std::uint32_t>(columns.stratigraphy.activeUnitCount[index]),
                                     static_cast<std::uint32_t>(columns.stratigraphy.layers.size()));
                        double updatedPerArea = 0.0;
                        for (std::uint32_t unitIndex = 0U; unitIndex < activeCount; ++unitIndex) {
                            double& carbonatePerArea =
                                columns.stratigraphy.layers[unitIndex]
                                    .carbonateCarbonDioxideMassPerAreaKilogramsPerSquareMeter[index];
                            carbonatePerArea *= normalizationScale;
                            updatedPerArea += carbonatePerArea;
                        }
                        const double deltaCarbonate = updatedPerArea * cellArea - previousMass;
                        blockDeltaCarbonate[offset] = deltaCarbonate;
                        if (deltaCarbonate > 0.0) {
                            const auto debit = detail::debitUreyCarbonateCationFromColumnSilicate(
                                columns, index, cellArea, deltaCarbonate);
                            if (debit.deltaVolatileInternalEnergyJoules != 0.0) {
                                world::accumulate(localDeltaEnergy, debit.deltaVolatileInternalEnergyJoules);
                            }
                            localExchange.accumulate(debit.surfaceExchange);
                        } else if (deltaCarbonate < 0.0) {
                            const double deltaEnergy = detail::creditUreyCarbonateCationToColumnSilicate(
                                columns, index, cellArea, -deltaCarbonate, false, safeEnthalpyPerKilogramCaO, false);
                            if (deltaEnergy != 0.0) {
                                world::accumulate(localDeltaEnergy, deltaEnergy);
                            }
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
                            const std::size_t index = blockBegin + offset;
                            planetColumns::scaleBiogenicCarbonateProportionally(columns, index,
                                                                                blockPreviousMass[offset]);
                            if (blockDeltaCarbonate[offset] < 0.0) {
                                detail::refreshColumnCrustThermalStateAfterCationTransfer(columns, index);
                            }
                        }
                    }
                }
                chunkSurfacePointer[chunkIndex] = localExchange.combined();
                chunkEnergyPointer[chunkIndex] = world::combined(localDeltaEnergy);
            });
        commitCarbonateChunkEnergyAndSurfaceExchange(columns, chunkDeltaEnergy.span(), chunkSurfaceExchanges.span());
    } else if (postStepTotal == 0.0 && targetTotal > 0.0) {
        detail::depositSpatialCarbonateMass(columns, targetTotal, reusableWeights, reusableBiogenicFractions, chunkSize,
                                            workQueue);
    }
}

} // namespace derivean::simulation::columnAtmosphere
