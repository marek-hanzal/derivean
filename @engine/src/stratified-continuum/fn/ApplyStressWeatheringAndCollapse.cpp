#include "stratified-continuum/fn/ApplyStressWeatheringAndCollapse.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

namespace {

struct DetachedTalusDeposit {
    double solidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double solidVolumeDepthMeters = 0.0;
    double carrierFluidMassPerAreaKilogramsPerSquareMeter = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> soluteMassPerAreaKilogramsPerSquareMeter{};
    std::uint32_t materialPropertyRowIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double weightedTemperatureSum = 0.0;
};

void accumulateDetachedMatter(DetachedTalusDeposit& deposit, const StratifiedColumnSpan& sourceSpan,
                              double solidMassRemoved, double fluidMassRemoved,
                              const std::array<double, maximumReactiveSoluteSpeciesCount>& soluteMassRemoved) noexcept {
    if (solidMassRemoved <= 0.0 && fluidMassRemoved <= 0.0) {
        return;
    }
    const double sourceDensity = std::max(sourceSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    if (solidMassRemoved > deposit.solidMassPerAreaKilogramsPerSquareMeter) {
        deposit.materialPropertyRowIndex = sourceSpan.materialPropertyRowIndex;
    }
    if (fluidMassRemoved > deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter) {
        deposit.carrierFluidPropertyRowIndex = sourceSpan.poreFluid.carrierFluidPropertyRowIndex;
    }
    deposit.solidMassPerAreaKilogramsPerSquareMeter += solidMassRemoved;
    deposit.solidVolumeDepthMeters += solidMassRemoved / sourceDensity;
    deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter += fluidMassRemoved;
    deposit.weightedTemperatureSum += solidMassRemoved * sourceSpan.temperatureKelvin;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] += soluteMassRemoved[speciesIndex];
    }
}

void flushTalusDepositOntoFloor(DetachedTalusDeposit& deposit, std::vector<StratifiedColumnSpan>& columnSpans,
                                double basalElevationMeters, const StratifiedContinuumMaterialCatalog& catalog,
                                double& drainedFluidPerAreaInOut,
                                std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutePerAreaInOut) {
    if (deposit.solidMassPerAreaKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
        drainedFluidPerAreaInOut += deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            drainedSolutePerAreaInOut[speciesIndex] += deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex];
        }
        deposit = DetachedTalusDeposit{};
        return;
    }

    const double floorElevationMeters =
        columnSpans.empty() ? basalElevationMeters : columnSpans.back().topElevationMeters;
    const double talusThicknessMeters =
        std::max(deposit.solidVolumeDepthMeters / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);

    StratifiedColumnSpan talusSpan{};
    talusSpan.bottomElevationMeters = floorElevationMeters;
    talusSpan.topElevationMeters = floorElevationMeters + talusThicknessMeters;
    talusSpan.materialPropertyRowIndex = deposit.materialPropertyRowIndex;
    talusSpan.solidMassKilogramsPerSquareMeter = deposit.solidMassPerAreaKilogramsPerSquareMeter;
    talusSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter =
        deposit.solidVolumeDepthMeters > 1.0e-12
            ? (deposit.solidMassPerAreaKilogramsPerSquareMeter / deposit.solidVolumeDepthMeters)
            : resolveSolidMaterialRow(catalog, deposit.materialPropertyRowIndex)
                  .solidGrainDensityKilogramsPerCubicMeter;
    talusSpan.cementationFraction = 0.0;
    talusSpan.brittleDamageFraction = 1.0;
    talusSpan.temperatureKelvin = deposit.weightedTemperatureSum / deposit.solidMassPerAreaKilogramsPerSquareMeter;
    talusSpan.poreFluid.carrierFluidPropertyRowIndex = deposit.carrierFluidPropertyRowIndex;
    talusSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
        deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter;
    talusSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter = deposit.soluteMassPerAreaKilogramsPerSquareMeter;

    synchronizeSpanDerivedState(talusSpan, catalog);
    detail::expelExcessFluidFromReducedPoreSpace(talusSpan, catalog, talusThicknessMeters, drainedFluidPerAreaInOut,
                                                 drainedSolutePerAreaInOut);
    synchronizeSpanDerivedState(talusSpan, catalog);

    columnSpans.push_back(talusSpan);
    deposit = DetachedTalusDeposit{};
}

void processSingleColumnWeatheringAndCollapse(std::size_t columnIndex, const StratifiedMatterVolume& volume,
                                              std::span<const StratifiedSpanStressSummary> stressSummaries,
                                              const StratifiedContinuumMaterialCatalog& catalog,
                                              const StratifiedEvolutionParameters& parameters, double stepDeltaSeconds,
                                              std::vector<StratifiedColumnSpan>& updatedColumnSpansOut,
                                              StratifiedVolumeBoundaryFluxes& localFluxOut,
                                              std::uint64_t& localCollapsedCountOut) {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double exportFraction = std::clamp(parameters.weatheredGrainExportFraction, 0.0, 1.0);

    updatedColumnSpansOut.clear();
    updatedColumnSpansOut.reserve((endOffset - beginOffset) + 1U);
    double drainedSolidPerArea = 0.0;
    double drainedFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolutePerArea{};
    double exportedSolidPerArea = 0.0;
    double exportedFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> exportedSolutePerArea{};

    DetachedTalusDeposit pendingFloorTalus{};
    bool cascadeCollapseActive = false;

    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        StratifiedColumnSpan span = volume.spans[spanIndex];
        const StratifiedSpanStressSummary& summary = stressSummaries[spanIndex];
        const bool separatedFromBelow =
            spanIndex == beginOffset || (span.bottomElevationMeters > volume.spans[spanIndex - 1U].topElevationMeters +
                                                                          verticalContactToleranceMeters);

        if (separatedFromBelow && !cascadeCollapseActive) {
            flushTalusDepositOntoFloor(pendingFloorTalus, updatedColumnSpansOut, volume.basalElevationMeters, catalog,
                                       drainedFluidPerArea, drainedSolutePerArea);
        }
        if (separatedFromBelow) {
            cascadeCollapseActive = false;
        }

        if (parameters.enableOverhangCollapse &&
            (!summary.isDirectlyGrounded && (summary.exceedsStructuralCapacity || cascadeCollapseActive))) {
            cascadeCollapseActive = true;
            ++localCollapsedCountOut;
            accumulateDetachedMatter(pendingFloorTalus, span, span.solidMassKilogramsPerSquareMeter,
                                     span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                                     span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
            continue;
        }

        if (parameters.enableStressControlledWeathering &&
            (summary.hasExposedAirGapBelow || summary.exposedLateralFaceFraction > 0.0)) {
            const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
            const double thicknessMeters =
                std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
            const double recessionRate = computeBruthansRecessionRateMetersPerSecond(
                solidRow, span.cementationFraction, span.poreFluid.saturationFraction, span.brittleDamageFraction,
                summary.compressiveStressMegapascals);
            const double recessionMeters = recessionRate * stepDeltaSeconds;

            double removedFraction = 0.0;
            if (summary.hasExposedAirGapBelow && recessionMeters > 0.0) {
                const double lowerCeilingTrimMeters = std::min(recessionMeters, thicknessMeters);
                removedFraction = std::clamp(lowerCeilingTrimMeters / thicknessMeters, 0.0, 1.0);
                span.bottomElevationMeters += lowerCeilingTrimMeters;
            } else if (summary.exposedLateralFaceFraction > 0.0 && recessionMeters > 0.0) {
                removedFraction = std::clamp((recessionMeters / std::max(volume.columnSpacingMeters, 1.0e-3)) *
                                                 summary.exposedLateralFaceFraction,
                                             0.0, 1.0);
            }

            if (removedFraction > 0.0) {
                const double removedSolid = span.solidMassKilogramsPerSquareMeter * removedFraction;
                const double removedFluid = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * removedFraction;
                std::array<double, maximumReactiveSoluteSpeciesCount> removedSolutes{};
                std::array<double, maximumReactiveSoluteSpeciesCount> talusSolutes{};
                span.solidMassKilogramsPerSquareMeter -= removedSolid;
                span.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= removedFluid;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    removedSolutes[speciesIndex] =
                        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * removedFraction;
                    span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -=
                        removedSolutes[speciesIndex];
                    exportedSolutePerArea[speciesIndex] += removedSolutes[speciesIndex] * exportFraction;
                    talusSolutes[speciesIndex] = removedSolutes[speciesIndex] * (1.0 - exportFraction);
                }
                exportedSolidPerArea += removedSolid * exportFraction;
                exportedFluidPerArea += removedFluid * exportFraction;
                accumulateDetachedMatter(pendingFloorTalus, span, removedSolid * (1.0 - exportFraction),
                                         removedFluid * (1.0 - exportFraction), talusSolutes);
            }
        }

        const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
        synchronizeSpanDerivedState(span, catalog);
        const double remainingThickness = span.topElevationMeters - span.bottomElevationMeters;
        if (remainingThickness <= minimumSpanThicknessMeters ||
            span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter ||
            span.porosityFraction > solidRow.percolationCollapsePorosityThreshold) {
            accumulateDetachedMatter(pendingFloorTalus, span, span.solidMassKilogramsPerSquareMeter,
                                     span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                                     span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
            continue;
        }
        updatedColumnSpansOut.push_back(span);
    }

    flushTalusDepositOntoFloor(pendingFloorTalus, updatedColumnSpansOut, volume.basalElevationMeters, catalog,
                               drainedFluidPerArea, drainedSolutePerArea);
    canonicalizeColumnSpans(updatedColumnSpansOut, catalog, drainedSolidPerArea, drainedFluidPerArea,
                            drainedSolutePerArea);

    localFluxOut.weatheredExportSolidMassKilograms =
        (exportedSolidPerArea + drainedSolidPerArea) * cellAreaSquareMeters;
    localFluxOut.weatheredExportCarrierFluidMassKilograms = exportedFluidPerArea * cellAreaSquareMeters;
    localFluxOut.seepageOutflowCarrierFluidMassKilograms = drainedFluidPerArea * cellAreaSquareMeters;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        localFluxOut.weatheredExportSoluteMassKilograms[speciesIndex] =
            exportedSolutePerArea[speciesIndex] * cellAreaSquareMeters;
        localFluxOut.seepageOutflowSoluteMassKilograms[speciesIndex] =
            drainedSolutePerArea[speciesIndex] * cellAreaSquareMeters;
    }
}

} // namespace

void applyStressControlledWeatheringAndCollapse(StratifiedMatterVolume& volume,
                                                std::span<const StratifiedSpanStressSummary> stressSummaries,
                                                const StratifiedContinuumMaterialCatalog& catalog,
                                                const StratifiedEvolutionParameters& parameters,
                                                double stepDeltaSeconds,
                                                StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                                std::uint64_t& collapsedSpanCountInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (columnCount == 0U || volume.spans.empty() || stressSummaries.size() != volume.spans.size()) {
        return;
    }

    std::vector<std::vector<StratifiedColumnSpan>> perColumnSpans(columnCount);
    std::vector<StratifiedVolumeBoundaryFluxes> columnFluxes(columnCount);
    std::vector<std::uint64_t> columnCollapsedCounts(columnCount, 0U);

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        processSingleColumnWeatheringAndCollapse(columnIndex, volume, stressSummaries, catalog, parameters,
                                                 stepDeltaSeconds, perColumnSpans[columnIndex],
                                                 columnFluxes[columnIndex], columnCollapsedCounts[columnIndex]);
    });

    detail::packCanonicalColumnSpansIntoVolume(perColumnSpans, volume);
    detail::reduceColumnBoundaryFluxes(columnFluxes, boundaryFluxesInOut);
    for (const std::uint64_t columnCollapsed : columnCollapsedCounts) {
        collapsedSpanCountInOut += columnCollapsed;
    }
}

} // namespace derivean::engine::stratifiedContinuum
