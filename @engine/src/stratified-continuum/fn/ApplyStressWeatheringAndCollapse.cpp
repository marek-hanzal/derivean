#include "stratified-continuum/fn/ApplyStressWeatheringAndCollapse.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalLateralTalusTransfer.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::engine::stratifiedContinuum {

namespace {

void processSingleColumnWeatheringAndCollapse(
    std::size_t columnIndex, const StratifiedMatterVolume& volume,
    std::span<const StratifiedSpanStressSummary> stressSummaries, const StratifiedContinuumMaterialCatalog& catalog,
    const StratifiedEvolutionParameters& parameters, double stepDeltaSeconds,
    StratifiedColumnSpanBucket& updatedColumnSpansOut,
    std::array<detail::DirectionalLateralTalusDrop, 4U>& emittedLateralDropsOut,
    StratifiedVolumeBoundaryFluxes& chunkFluxInOut, std::uint64_t& chunkCollapsedCountInOut, bool& chunkMutatedInOut) {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double exportFraction = std::clamp(parameters.weatheredGrainExportFraction, 0.0, 1.0);

    updatedColumnSpansOut.clear();
    updatedColumnSpansOut.reserve((endOffset - beginOffset) + 2U);
    double drainedSolidPerArea = 0.0;
    double drainedFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolutePerArea{};
    double exportedSolidPerArea = 0.0;
    double exportedFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> exportedSolutePerArea{};

    detail::DetachedTalusDeposit pendingFloorTalus{};
    bool cascadeCollapseActive = false;
    std::size_t activeAirGapInsertionIndex = 0U;

    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        StratifiedColumnSpan span = volume.spans[spanIndex];
        const StratifiedSpanStressSummary& summary = stressSummaries[spanIndex];
        const bool separatedFromBelow =
            spanIndex == beginOffset || (span.bottomElevationMeters > volume.spans[spanIndex - 1U].topElevationMeters +
                                                                          verticalContactToleranceMeters);

        if (separatedFromBelow) {
            cascadeCollapseActive = false;
            if (pendingFloorTalus.hasAnyMass()) {
                chunkMutatedInOut = true;
                detail::depositTalusAtInsertionIndex(pendingFloorTalus, updatedColumnSpansOut,
                                                     updatedColumnSpansOut.size(), volume.basalElevationMeters,
                                                     span.bottomElevationMeters, catalog, drainedSolidPerArea,
                                                     drainedFluidPerArea, drainedSolutePerArea);
            }
            activeAirGapInsertionIndex = updatedColumnSpansOut.size();
        }

        if (parameters.enableOverhangCollapse &&
            (!summary.isDirectlyGrounded && (summary.exceedsStructuralCapacity || cascadeCollapseActive))) {
            cascadeCollapseActive = true;
            chunkMutatedInOut = true;
            ++chunkCollapsedCountInOut;
            detail::accumulateDetachedMatter(pendingFloorTalus, span, span.solidMassKilogramsPerSquareMeter,
                                             span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                                             span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
            continue;
        }

        if (parameters.enableStressControlledWeathering &&
            (summary.hasExposedAirGapBelow || summary.exposedLateralFaceFraction > 0.0)) {
            const SolidMatrixPropertyRow solidRow = evaluateEffectiveSolidMatrixRow(span, catalog);
            const double thicknessMeters =
                std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
            const double recessionRate = computeBruthansRecessionRateMetersPerSecond(
                solidRow, static_cast<double>(span.cementationFraction),
                static_cast<double>(span.poreFluid.saturationFraction), static_cast<double>(span.brittleDamageFraction),
                summary.compressiveStressMegapascals);
            const double recessionMeters = recessionRate * stepDeltaSeconds;

            double removedFraction = 0.0;
            bool isBasalSoffitWeathering = false;
            if (summary.hasExposedAirGapBelow && recessionMeters > 0.0) {
                const double lowerCeilingTrimMeters = std::min(recessionMeters, thicknessMeters);
                removedFraction = std::clamp(lowerCeilingTrimMeters / thicknessMeters, 0.0, 1.0);
                span.bottomElevationMeters += lowerCeilingTrimMeters;
                isBasalSoffitWeathering = true;
            } else if (summary.exposedLateralFaceFraction > 0.0 && recessionMeters > 0.0) {
                removedFraction = std::clamp((recessionMeters / std::max(volume.columnSpacingMeters, 1.0e-3)) *
                                                 summary.exposedLateralFaceFraction,
                                             0.0, 1.0);
            }

            if (removedFraction > 0.0) {
                chunkMutatedInOut = true;
                const double removedSolid = span.solidMassKilogramsPerSquareMeter * removedFraction;
                const double removedFluid = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * removedFraction;
                std::array<double, maximumReactiveSoluteSpeciesCount> talusSolutes{};
                span.solidMassKilogramsPerSquareMeter -= removedSolid;
                span.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= removedFluid;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    const double removedSolute =
                        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * removedFraction;
                    span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -= removedSolute;
                    exportedSolutePerArea[speciesIndex] += removedSolute * exportFraction;
                    talusSolutes[speciesIndex] = removedSolute * (1.0 - exportFraction);
                }
                exportedSolidPerArea += removedSolid * exportFraction;
                exportedFluidPerArea += removedFluid * exportFraction;
                const double localSolid = removedSolid * (1.0 - exportFraction);
                const double localFluid = removedFluid * (1.0 - exportFraction);
                if (isBasalSoffitWeathering || !summary.isDirectlyGrounded) {
                    detail::accumulateDetachedMatter(pendingFloorTalus, span, localSolid, localFluid, talusSolutes);
                } else {
                    detail::emitLateralWallTalusToExposedNeighbors(
                        columnIndex, span, volume, localSolid, localFluid, talusSolutes, emittedLateralDropsOut,
                        exportedSolidPerArea, exportedFluidPerArea, exportedSolutePerArea);
                }
            }
        }

        const SolidMatrixPropertyRow solidRow = evaluateEffectiveSolidMatrixRow(span, catalog);
        synchronizeSpanDerivedState(span, catalog);
        const double remainingThickness = span.topElevationMeters - span.bottomElevationMeters;
        if (remainingThickness <= minimumSpanThicknessMeters ||
            span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter ||
            static_cast<double>(span.porosityFraction) > solidRow.percolationCollapsePorosityThreshold) {
            chunkMutatedInOut = true;
            detail::accumulateDetachedMatter(pendingFloorTalus, span, span.solidMassKilogramsPerSquareMeter,
                                             span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                                             span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
            continue;
        }

        // Flush detached soffit/unsupported talus onto the underlying floor BEFORE pushing the surviving roof span.
        if (pendingFloorTalus.hasAnyMass()) {
            chunkMutatedInOut = true;
            const std::size_t countBefore = updatedColumnSpansOut.size();
            const std::size_t insertIndex = activeAirGapInsertionIndex;
            const double ceilingCap = (insertIndex < updatedColumnSpansOut.size())
                                          ? updatedColumnSpansOut[insertIndex].bottomElevationMeters
                                          : span.bottomElevationMeters;
            detail::depositTalusAtInsertionIndex(pendingFloorTalus, updatedColumnSpansOut, insertIndex,
                                                 volume.basalElevationMeters, ceilingCap, catalog, drainedSolidPerArea,
                                                 drainedFluidPerArea, drainedSolutePerArea);
            activeAirGapInsertionIndex += (updatedColumnSpansOut.size() - countBefore);
        }
        updatedColumnSpansOut.push_back(span);
        if (summary.isDirectlyGrounded) {
            activeAirGapInsertionIndex = updatedColumnSpansOut.size();
        }
    }

    if (pendingFloorTalus.hasAnyMass()) {
        chunkMutatedInOut = true;
        detail::depositTalusAtInsertionIndex(pendingFloorTalus, updatedColumnSpansOut, updatedColumnSpansOut.size(),
                                             volume.basalElevationMeters, std::numeric_limits<double>::infinity(),
                                             catalog, drainedSolidPerArea, drainedFluidPerArea, drainedSolutePerArea);
    }

    chunkFluxInOut.weatheredExportSolidMassKilograms +=
        (exportedSolidPerArea + drainedSolidPerArea) * cellAreaSquareMeters;
    chunkFluxInOut.weatheredExportCarrierFluidMassKilograms += exportedFluidPerArea * cellAreaSquareMeters;
    chunkFluxInOut.seepageOutflowCarrierFluidMassKilograms += drainedFluidPerArea * cellAreaSquareMeters;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        chunkFluxInOut.weatheredExportSoluteMassKilograms[speciesIndex] +=
            exportedSolutePerArea[speciesIndex] * cellAreaSquareMeters;
        chunkFluxInOut.seepageOutflowSoluteMassKilograms[speciesIndex] +=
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
                                                std::uint64_t& collapsedSpanCountInOut, bool* anySpanMutatedOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (columnCount == 0U || volume.spans.empty() || stressSummaries.size() != volume.spans.size()) {
        if (anySpanMutatedOut != nullptr) {
            *anySpanMutatedOut = false;
        }
        return;
    }

    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    const std::size_t chunkCount = detail::computeFluxReductionChunkCount(columnCount);
    workspace.chunkedSpansArena.resetForColumns(columnCount);
    workspace.emittedLateralDrops.assign(columnCount, std::array<detail::DirectionalLateralTalusDrop, 4U>{});
    workspace.chunkBoundaryFluxes.assign(chunkCount, StratifiedVolumeBoundaryFluxes{});
    workspace.chunkEventCounts.assign(chunkCount, 0U);
    workspace.chunkMutatedFlags.assign(chunkCount, 0U);

    detail::runDeterministicIndexBatch(chunkCount, parameters.workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * detail::deterministicFluxReductionChunkColumns;
        const std::size_t endColumn =
            std::min(columnCount, beginColumn + detail::deterministicFluxReductionChunkColumns);
        StratifiedVolumeBoundaryFluxes chunkFlux{};
        std::uint64_t chunkCollapsed = 0U;
        bool chunkMutated = false;
        StratifiedColumnSpanBucket columnBucket{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            processSingleColumnWeatheringAndCollapse(
                columnIndex, volume, stressSummaries, catalog, parameters, stepDeltaSeconds, columnBucket,
                workspace.emittedLateralDrops[columnIndex], chunkFlux, chunkCollapsed, chunkMutated);
            workspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex, columnBucket.asSpan());
        }
        workspace.chunkBoundaryFluxes[chunkIndex] = chunkFlux;
        workspace.chunkEventCounts[chunkIndex] = chunkCollapsed;
        workspace.chunkMutatedFlags[chunkIndex] = chunkMutated ? 1U : 0U;
    });

    detail::gatherAndCanonicalizeLateralTalus(volume, catalog, parameters.workQueue, workspace.emittedLateralDrops,
                                              workspace.chunkedSpansArena, workspace.secondaryChunkedSpansArena,
                                              workspace.chunkBoundaryFluxes, workspace.chunkMutatedFlags);
    bool anySpanMutated = false;
    for (const std::uint8_t mutatedFlag : workspace.chunkMutatedFlags) {
        if (mutatedFlag != 0U) {
            anySpanMutated = true;
            break;
        }
    }
    if (anySpanMutated) {
        detail::packChunkedColumnSpansIntoVolume(workspace.secondaryChunkedSpansArena, volume);
    }
    detail::reduceColumnBoundaryFluxes(workspace.chunkBoundaryFluxes, boundaryFluxesInOut);
    for (const std::uint64_t chunkCollapsed : workspace.chunkEventCounts) {
        collapsedSpanCountInOut += chunkCollapsed;
    }
    if (anySpanMutatedOut != nullptr) {
        *anySpanMutatedOut = anySpanMutated;
    }
}

} // namespace derivean::engine::stratifiedContinuum
