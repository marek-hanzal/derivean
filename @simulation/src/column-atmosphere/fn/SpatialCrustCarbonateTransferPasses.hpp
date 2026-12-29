#pragma once

#include "column-atmosphere/fn/SpatialCrustCarbonateWeights.hpp"
#include "column-atmosphere/fn/TransferUreyCarbonateCation.hpp"
#include "column-atmosphere/fn/WithdrawSpatialCrustCarbonatePass.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/HorizonPhysicalProperties.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncBiogenicCarbonateSubpartition.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::simulation::columnAtmosphere::detail {

inline void stageCarbonateDepositOntoColumnStratigraphy(
    planetColumns::PlanetColumns& columns, std::size_t cellIndex, double addedCarbonateKilograms,
    const planetColumns::AmbientSurfaceSoluteRatios& ambientSoluteRatios,
    planetColumns::CompensatedSurfaceFluidAndSoluteExchange& localExchange,
    world::CompensatedSum& localDeltaVolatileEnergy) noexcept {
    if (!(addedCarbonateKilograms > 0.0)) {
        return;
    }
    const double cellArea = std::max(columns.grid->cellAreasSquareMeters[cellIndex], 1.0);
    const double inverseArea = 1.0 / cellArea;

    // Debit stoichiometric Urey CaO cation mass from host silicate rock before depositing CaCO3.
    const auto cationTransfer =
        debitUreyCarbonateCationFromColumnSilicate(columns, cellIndex, cellArea, addedCarbonateKilograms);
    if (cationTransfer.deltaVolatileInternalEnergyJoules != 0.0) {
        world::accumulate(localDeltaVolatileEnergy, cationTransfer.deltaVolatileInternalEnergyJoules);
    }
    localExchange.accumulate(cationTransfer.surfaceExchange);

    const double unfrozenWaterMass =
        std::max(0.0, columns.waterMassKilograms[cellIndex] - columns.surfaceIceMassKilograms[cellIndex]);
    const double unfrozenWaterPerArea = unfrozenWaterMass * inverseArea;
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
    request.availableUnfrozenSurfaceWaterPerAreaKilogramsPerSquareMeter = unfrozenWaterPerArea;
    request.availableSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter =
        unfrozenWaterPerArea * ambientSoluteRatios.carbonateSolutePerWaterMass;
    request.availableSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter =
        unfrozenWaterPerArea * ambientSoluteRatios.silicaSolutePerWaterMass;
    request.availableSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter =
        unfrozenWaterPerArea * ambientSoluteRatios.haliteSaltPerWaterMass;
    const auto deposition = columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, cellIndex, request);
    if (deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter > 0.0) {
        planetColumns::withdrawUnfrozenSurfaceWaterForPoreSaturation(
            columns, cellIndex, deposition.withdrawnSurfaceWaterPerAreaKilogramsPerSquareMeter * cellArea);
    }
    localExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
        .surfaceRunoffWaterMassKilograms = 0.0,
        .dissolvedCarbonateSoluteMassKilograms =
            -deposition.withdrawnSurfaceCarbonateSolutePerAreaKilogramsPerSquareMeter * cellArea,
        .dissolvedSilicaSoluteMassKilograms =
            -deposition.withdrawnSurfaceSilicaAndIronSolutePerAreaKilogramsPerSquareMeter * cellArea,
        .dissolvedHaliteSaltMassKilograms =
            -deposition.withdrawnSurfaceHaliteSaltsSolutePerAreaKilogramsPerSquareMeter * cellArea,
    });
}

inline void finalizeCarbonateBiogenicDepositAtCell(planetColumns::PlanetColumns& columns, std::size_t cellIndex,
                                                   double addedCarbonateKilograms, double biogenicFraction) noexcept {
    const double addedBiogenic = addedCarbonateKilograms * std::clamp(biogenicFraction, 0.0, 1.0);
    if (addedBiogenic > 0.0 && cellIndex < columns.biogenicCarbonateCarbonDioxideMassKilograms.size()) {
        columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] =
            std::min(columns.crustCarbonateCarbonDioxideMassKilograms[cellIndex],
                     columns.biogenicCarbonateCarbonDioxideMassKilograms[cellIndex] + addedBiogenic);
    }
}

inline void depositSpatialCarbonateMass(planetColumns::PlanetColumns& columns, double massToDepositKilograms,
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
                    const auto sample = evaluateCarbonateDepositionWeights(columns, index, area, tier);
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

    const auto ambientSoluteRatios = planetColumns::computeAmbientSurfaceSoluteRatios(columns, workQueue);
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkSurfaceExchanges(
        chunkCount);
    planetColumns::DeterministicChunkBuffer<double> chunkDeltaVolatileEnergy(chunkCount, 0.0);
    auto* chunkSurfacePointer = chunkSurfaceExchanges.data();
    double* chunkEnergyPointer = chunkDeltaVolatileEnergy.data();

    planetColumns::dispatchDeterministicChunks(
        cellCount, chunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localDeposited{};
            world::CompensatedSum localDeltaEnergy{};
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localExchange{};
            constexpr std::size_t tileColumnCount = 64U;
            std::array<double, tileColumnCount> blockShares{};
            for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                const std::size_t blockCount = blockEnd - blockBegin;
                std::uint64_t mutatedMask = 0ULL;
                for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                    const std::size_t index = blockBegin + offset;
                    if (index == lastPositive || !(weights[index] > 0.0)) {
                        continue;
                    }
                    const double share = massToDepositKilograms * (weights[index] / totalWeight);
                    blockShares[offset] = share;
                    if (share > 0.0) {
                        stageCarbonateDepositOntoColumnStratigraphy(columns, index, share, ambientSoluteRatios,
                                                                    localExchange, localDeltaEnergy);
                        mutatedMask |= (1ULL << offset);
                    }
                    world::accumulate(localDeposited, share);
                }
                if (mutatedMask == 0ULL) {
                    continue;
                }
                planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(columns.stratigraphy, blockBegin,
                                                                           mutatedMask, sharedDerivedOutputs);
                for (std::size_t offset = 0U; offset < blockCount; ++offset) {
                    if ((mutatedMask & (1ULL << offset)) != 0ULL) {
                        const std::size_t index = blockBegin + offset;
                        finalizeCarbonateBiogenicDepositAtCell(columns, index, blockShares[offset],
                                                               biogenicFractions[index]);
                    }
                }
            }
            chunkWeightPointer[chunkIndex] = world::combined(localDeposited);
            chunkSurfacePointer[chunkIndex] = localExchange.combined();
            chunkEnergyPointer[chunkIndex] = world::combined(localDeltaEnergy);
        });

    auto totalExchange = planetColumns::sumDeterministicSurfaceExchangeChunks(chunkSurfaceExchanges.span());
    double totalDeltaEnergy = planetColumns::sumDeterministicChunkTotals(chunkDeltaVolatileEnergy.span());
    const double remainder =
        std::max(0.0, massToDepositKilograms - planetColumns::sumDeterministicChunkTotals(chunkWeightSums.span()));
    if (remainder > 0.0) {
        world::CompensatedSum remainderEnergy{};
        planetColumns::CompensatedSurfaceFluidAndSoluteExchange remainderExchange{};
        stageCarbonateDepositOntoColumnStratigraphy(columns, lastPositive, remainder, ambientSoluteRatios,
                                                    remainderExchange, remainderEnergy);
        planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, lastPositive);
        finalizeCarbonateBiogenicDepositAtCell(columns, lastPositive, remainder, biogenicFractions[lastPositive]);
        totalExchange.add(remainderExchange.combined());
        totalDeltaEnergy += world::combined(remainderEnergy);
    }
    if (totalDeltaEnergy != 0.0) {
        columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules =
            std::max(0.0, columns.atmosphere.volatileAndAtmosphereInternalEnergyJoules + totalDeltaEnergy);
    }
    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(columns, totalExchange);
}

} // namespace derivean::simulation::columnAtmosphere::detail
