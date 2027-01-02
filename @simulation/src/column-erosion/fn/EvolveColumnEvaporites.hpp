#pragma once

#include "column-erosion/constant/ColumnErosionConstants.hpp"
#include "column-erosion/constant/RockCycleLithologyConstants.hpp"
#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "column-hydrosphere/schema/HydrosphereErosionClimateContext.hpp"
#include "column-stratigraphy/constant/ColumnStratigraphyConstants.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyAccess.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyDeposition.hpp"
#include "column-stratigraphy/fn/ColumnStratigraphyExcavation.hpp"
#include "math/fn/Smoothstep.hpp"
#include "matter/fn/MaterialTotals.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/fn/DeterministicColumnChunks.hpp"
#include "planet-columns/fn/SurfaceSoluteExchangeHelpers.hpp"
#include "planet-columns/fn/SyncPlanetColumnStratigraphy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnErosion::detail {

// Pass 1 of closed evaporite evolution (Warren 2010): parallel deterministic dissolution of submerged and humid-flushed
// evaporite beds across all Voronoi columns with 64-column L1-tiled stratigraphy refresh (1T == NT bitwise identical),
// crediting exact removed salt mass back into columns.atmosphere.dissolvedSurfaceSaltMassKilograms.
inline void dissolveColumnEvaporitesInParallel(
    planetColumns::PlanetColumns& columns, const columnHydrosphere::HydrosphereErosionClimateContext& climateContext,
    double durationSeconds, std::size_t cellChunkSize, core::WorkQueue* workQueue) {
    if (!columns.grid || columns.columnCount() == 0U || !(durationSeconds > 0.0)) {
        return;
    }
    const auto& grid = *columns.grid;
    const std::size_t cellCount = columns.columnCount();
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    planetColumns::DeterministicChunkBuffer<planetColumns::SurfaceFluidAndSoluteExchange> chunkExchangeBuffer(
        chunkCount);
    auto* chunkExchangePointer = chunkExchangeBuffer.data();

    const double submergedRetention = std::exp(-std::min(durationSeconds / evaporiteDissolutionTimescaleSeconds, 80.0));
    const auto sharedDerivedOutputs = planetColumns::buildStratigraphyDerivedOutputBuffers(columns);

    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            planetColumns::CompensatedSurfaceFluidAndSoluteExchange localSurfaceExchange{};
            constexpr std::size_t tileColumnCount = 64U;
            for (std::size_t blockBegin = beginIndex; blockBegin < endIndex; blockBegin += tileColumnCount) {
                const std::size_t blockEnd = std::min(blockBegin + tileColumnCount, endIndex);
                std::uint64_t mutatedMask = 0ULL;
                for (std::size_t index = blockBegin; index < blockEnd; ++index) {
                    const double currentThickness = columns.evaporiteThicknessMeters[index];
                    if (!(currentThickness > 0.0)) {
                        continue;
                    }
                    const auto cellIndex = static_cast<std::uint32_t>(index);
                    const bool isSubmerged = columns.waterMassKilograms[cellIndex] > 0.0;
                    double targetThicknessMeters = currentThickness;
                    if (isSubmerged) {
                        targetThicknessMeters = currentThickness * submergedRetention;
                    } else {
                        if (climateContext.subBoilingMask[cellIndex] == 0U) {
                            continue;
                        }
                        const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
                        const double surfaceAccessibleLiquidFraction =
                            planetColumns::computeSurfaceAccessibleCrustMeltFraction(
                                surfaceTemperature, columns.surfaceLiquidFraction[cellIndex],
                                columns.lithosphereThicknessMeters[cellIndex]);
                        if (surfaceAccessibleLiquidFraction > magmaticLithologyResetLiquidFractionLowerThreshold) {
                            continue;
                        }
                        const double unfrozenFactor =
                            math::evaluateSmoothStep(fluvialFrozenRunoffLowerTemperatureKelvin,
                                                     fluvialFrozenRunoffUpperTemperatureKelvin, surfaceTemperature);
                        if (!(unfrozenFactor > 0.0)) {
                            continue;
                        }
                        const double grossPrecipitation = climateContext.grossPrecipitationMetersPerSecond[cellIndex];
                        const double potentialEvaporation =
                            climateContext.potentialEvaporationMetersPerSecond[cellIndex];
                        const double aridityIndex =
                            std::clamp(std::max(0.0, potentialEvaporation) /
                                           std::max(grossPrecipitation,
                                                    columnHydrosphere::budykoAridityDenominatorFloorMetersPerSecond),
                                       0.0, columnHydrosphere::maximumBudykoAridityIndex);
                        if (!(aridityIndex < evaporiteHumidDissolutionUpperAridityIndex)) {
                            continue;
                        }
                        const double humidDissolutionWeight =
                            (1.0 - math::evaluateSmoothStep(evaporiteHumidDissolutionLowerAridityIndex,
                                                            evaporiteHumidDissolutionUpperAridityIndex, aridityIndex)) *
                            unfrozenFactor;
                        targetThicknessMeters =
                            currentThickness * std::exp(-std::min((humidDissolutionWeight * durationSeconds) /
                                                                      evaporiteDissolutionTimescaleSeconds,
                                                                  80.0));
                    }

                    const double clampedTarget = targetThicknessMeters > 1.0e-9 ? targetThicknessMeters : 0.0;
                    const double removedThickness = std::max(0.0, currentThickness - clampedTarget);
                    if (!(removedThickness > 0.0)) {
                        continue;
                    }
                    const double clampedArea = std::max(grid.cellAreasSquareMeters[cellIndex], 1.0);
                    const double removedPerArea =
                        removedThickness * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
                    const auto removal = columnStratigraphy::removeExplicitConstituentsTopDownFromColumnStratigraphy(
                        columns.stratigraphy, cellIndex, 0.0, 0.0, 0.0, 0.0, 0.0, removedPerArea, 0.0, false);
                    const double runoff =
                        removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter > 0.0
                            ? planetColumns::returnLiberatedPoreFluidToColumnOrAtmosphereRunoff(
                                  columns, cellIndex,
                                  removal.liberatedPoreFluidMassPerAreaKilogramsPerSquareMeter * clampedArea)
                            : 0.0;
                    localSurfaceExchange.accumulate(planetColumns::SurfaceFluidAndSoluteExchange{
                        .surfaceRunoffWaterMassKilograms = runoff,
                        .dissolvedCarbonateSoluteMassKilograms =
                            removal.liberatedCarbonateSoluteMassPerAreaKilogramsPerSquareMeter * clampedArea,
                        .dissolvedSilicaSoluteMassKilograms =
                            removal.liberatedSilicaAndIronSoluteMassPerAreaKilogramsPerSquareMeter * clampedArea,
                        .dissolvedHaliteSaltMassKilograms =
                            (removal.removedEvaporiteMassPerAreaKilogramsPerSquareMeter +
                             removal.liberatedHaliteSaltsSoluteMassPerAreaKilogramsPerSquareMeter) *
                            clampedArea,
                    });
                    mutatedMask |= (1ULL << (index - blockBegin));
                }
                if (mutatedMask != 0ULL) {
                    planetColumns::refreshMutatedColumnStratigraphyMaskInBlock(columns.stratigraphy, blockBegin,
                                                                               mutatedMask, sharedDerivedOutputs);
                }
            }
            chunkExchangePointer[chunkIndex] = localSurfaceExchange.combined();
        });

    planetColumns::commitSurfaceFluidAndSoluteExchangeToAtmosphere(
        columns, planetColumns::sumDeterministicSurfaceExchangeChunks(chunkExchangeBuffer.span()));
}

// Evaluates arid closed-basin evaporite precipitation demand [kg] for one dry endorheic sink during the fluvial sweep.
[[nodiscard]] inline double evaluateAridEndorheicEvaporitePrecipitationDemandKilograms(
    const planetColumns::PlanetColumns& columns, std::uint32_t cellIndex, bool isSubBoiling,
    double cellAreaSquareMeters, double catchmentDischargeCubicMetersPerSecond,
    double grossPrecipitationMetersPerSecond, double potentialEvaporationMetersPerSecond,
    double durationSeconds) noexcept {
    if (!isSubBoiling || !(durationSeconds > 0.0) || !(catchmentDischargeCubicMetersPerSecond > 0.0) ||
        !(potentialEvaporationMetersPerSecond > grossPrecipitationMetersPerSecond)) {
        return 0.0;
    }
    const double surfaceTemperature = columns.surfaceTemperatureKelvin[cellIndex];
    if (!(surfaceTemperature > evaporiteBrineFreezingTemperatureKelvin)) {
        return 0.0;
    }
    const double surfaceAccessibleLiquidFraction = planetColumns::computeSurfaceAccessibleCrustMeltFraction(
        surfaceTemperature, columns.surfaceLiquidFraction[cellIndex], columns.lithosphereThicknessMeters[cellIndex]);
    if (surfaceAccessibleLiquidFraction > magmaticLithologyResetLiquidFractionLowerThreshold) {
        return 0.0;
    }
    const double clampedArea = std::max(cellAreaSquareMeters, 1.0);
    const double currentThickness = std::max(0.0, columns.evaporiteThicknessMeters[cellIndex]);
    const double netEvaporativeDeficitMetersPerSecond =
        std::max(0.0, potentialEvaporationMetersPerSecond - grossPrecipitationMetersPerSecond);
    const double evaporativeFluxCapacity = clampedArea * netEvaporativeDeficitMetersPerSecond;
    const double evaporatedRunoffFlux = std::min(catchmentDischargeCubicMetersPerSecond, evaporativeFluxCapacity);
    const double soluteMassKilograms =
        evaporatedRunoffFlux * evaporiteRunoffSoluteConcentrationKilogramsPerCubicMeter * durationSeconds;
    const double maximumAddedThickness =
        std::max(0.0, planetColumns::maximumEvaporiteThicknessMeters - currentThickness);
    const double maximumAddedMassKilograms =
        maximumAddedThickness * clampedArea * columnStratigraphy::evaporiteGrainDensityKilogramsPerCubicMeter;
    return std::min(soluteMassKilograms, maximumAddedMassKilograms);
}

// Pass 2 of closed evaporite evolution: deterministically sums basin precipitation demands across chunks, limits
// deposition uniformly by available columns.atmosphere.dissolvedSurfaceSaltMassKilograms (exact 1T == NT parity),
// deposits precipitated evaporite into stratigraphy, and debits exact deposited salt from the dissolved reservoir.
inline void commitLimitedEvaporitePrecipitationPass(planetColumns::PlanetColumns& columns,
                                                    std::span<const double> cellPrecipitationDemandKilograms,
                                                    std::size_t cellChunkSize, core::WorkQueue* workQueue) {
    const std::size_t cellCount = columns.columnCount();
    if (!columns.grid || cellCount == 0U || cellPrecipitationDemandKilograms.size() != cellCount) {
        return;
    }
    const double availableDissolvedSalt = std::max(0.0, columns.atmosphere.dissolvedSurfaceSaltMassKilograms);
    if (!(availableDissolvedSalt > 0.0)) {
        return;
    }
    const std::size_t chunkCount = planetColumns::computeDeterministicChunkCount(cellCount, cellChunkSize);
    planetColumns::DeterministicChunkBuffer<double> chunkDemandSums(chunkCount, 0.0);
    double* chunkDemandPointer = chunkDemandSums.data();
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localDemand{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double demand = cellPrecipitationDemandKilograms[index];
                if (demand > 0.0) {
                    world::accumulate(localDemand, demand);
                }
            }
            chunkDemandPointer[chunkIndex] = world::combined(localDemand);
        });
    const double totalDemand = planetColumns::sumDeterministicChunkTotals(chunkDemandSums.span());
    if (!(totalDemand > 0.0)) {
        return;
    }

    const double uniformSaltScale = std::min(1.0, availableDissolvedSalt / totalDemand);
    const auto& grid = *columns.grid;
    columnStratigraphy::reserveAdditionalStratigraphySlots(columns.stratigraphy, 1U);
    planetColumns::dispatchDeterministicChunks(
        cellCount, cellChunkSize, workQueue,
        [&](std::size_t chunkIndex, std::size_t beginIndex, std::size_t endIndex) noexcept {
            world::CompensatedSum localPrecipitated{};
            for (std::size_t index = beginIndex; index < endIndex; ++index) {
                const double demand = cellPrecipitationDemandKilograms[index];
                if (!(demand > 0.0)) {
                    continue;
                }
                const double actualSaltMass = demand * uniformSaltScale;
                if (!(actualSaltMass > 0.0)) {
                    continue;
                }
                const double cellArea = std::max(grid.cellAreasSquareMeters[index], 1.0);
                columnStratigraphy::StratigraphicDepositionRequest request{};
                request.evaporiteMassPerAreaKilogramsPerSquareMeter = actualSaltMass / cellArea;
                request.initialPorosityFraction = columnStratigraphy::evaporiteInitialPorosityFraction;
                request.initialCementationFraction = 0.5F;
                static_cast<void>(
                    columnStratigraphy::depositOntoColumnStratigraphy(columns.stratigraphy, index, request));
                planetColumns::refreshColumnDerivedAggregatesFromStratigraphy(columns, index);
                world::accumulate(localPrecipitated, actualSaltMass);
            }
            chunkDemandPointer[chunkIndex] = world::combined(localPrecipitated);
        });
    const double totalPrecipitatedSalt = planetColumns::sumDeterministicChunkTotals(chunkDemandSums.span());
    if (totalPrecipitatedSalt > 0.0) {
        columns.atmosphere.dissolvedSurfaceSaltMassKilograms =
            std::max(0.0, columns.atmosphere.dissolvedSurfaceSaltMassKilograms - totalPrecipitatedSalt);
    }
}

} // namespace derivean::simulation::columnErosion::detail
