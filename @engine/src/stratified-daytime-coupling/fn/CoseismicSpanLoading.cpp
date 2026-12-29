#include "stratified-daytime-coupling/fn/CoseismicSpanLoading.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalCoseismicLoadingHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalSlopeInstabilityRoutingHelpers.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void applyCoseismicSpanLoading(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                               CoupledSurfaceFlowTarget* surfaceFlowTarget, const CoseismicLoadingForcing& forcing,
                               core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                               CoseismicSpanLoadingDiagnostics& diagnosticsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const double directionalHorizontal = std::hypot(forcing.groundAccelerationEastMetersPerSecondSquared,
                                                    forcing.groundAccelerationNorthMetersPerSecondSquared);
    const double baseHorizontal =
        std::max(std::max(0.0, forcing.peakGroundAccelerationHorizontalMetersPerSecondSquared), directionalHorizontal);
    const double baseVertical = std::max(std::max(0.0, forcing.peakGroundAccelerationVerticalMetersPerSecondSquared),
                                         std::abs(forcing.groundAccelerationUpMetersPerSecondSquared));
    const double baseDynamicShearMegapascals = std::max(0.0, forcing.dynamicShearStressPascals) / pascalsPerMegapascal;
    const double baseShearStrain = std::max(0.0, forcing.coseismicShearStrain);
    if (!forcing.enableCoseismicLoading || columnCount == 0U || volume.spans.empty() ||
        (baseHorizontal == 0.0 && baseVertical == 0.0 && baseDynamicShearMegapascals == 0.0 &&
         baseShearStrain == 0.0)) {
        return;
    }

    StratifiedEvolutionParameters stressParameters{};
    stressParameters.workQueue = workQueue;
    const std::vector<StratifiedSpanStressSummary> stressSummaries =
        evaluateStratifiedStressField(volume, catalog, stressParameters);

    const double gravity = std::max(catalog.surfaceGravityMetersPerSecondSquared, 0.05);
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double damageThreshold = std::max(forcing.damageInitiationAccelerationMetersPerSecondSquared, 0.05);
    const bool hasSignedHorizontal = directionalHorizontal > 0.0;
    const bool hasSignedVertical = forcing.groundAccelerationUpMetersPerSecondSquared != 0.0;

    auto& continuumWorkspace = stratifiedContinuum::detail::acquireStratifiedContinuumStepWorkspace();
    auto& daytimeWorkspace = detail::acquireDaytimeCouplingWorkspace();
    continuumWorkspace.chunkedSpansArena.resetForColumns(columnCount);
    daytimeWorkspace.debrisRecords.resetForColumns(columnCount);
    const std::size_t chunkCount = continuumWorkspace.chunkedSpansArena.activeChunkCount;
    daytimeWorkspace.chunkCollapsedCounts.assign(chunkCount, 0U);
    daytimeWorkspace.chunkFracturedCounts.assign(chunkCount, 0U);
    daytimeWorkspace.chunkBallisticSolid.assign(chunkCount, 0.0);
    daytimeWorkspace.chunkBallisticFluidByRow.assign(chunkCount, {});
    daytimeWorkspace.chunkBallisticSolutes.assign(chunkCount, {});
    daytimeWorkspace.chunkDrainedSolid.assign(chunkCount, 0.0);
    daytimeWorkspace.chunkDrainedFluidByRow.assign(chunkCount, {});
    daytimeWorkspace.chunkDrainedSolutes.assign(chunkCount, {});

    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicChunkColumns);
        auto& chunkDebris = daytimeWorkspace.debrisRecords.chunkEvents[chunkIndex];
        auto& chunkCollapsed = daytimeWorkspace.chunkCollapsedCounts[chunkIndex];
        auto& chunkFractured = daytimeWorkspace.chunkFracturedCounts[chunkIndex];
        auto& chunkBallisticSolid = daytimeWorkspace.chunkBallisticSolid[chunkIndex];
        auto& chunkBallisticFluid = daytimeWorkspace.chunkBallisticFluidByRow[chunkIndex];
        auto& chunkBallisticSolutes = daytimeWorkspace.chunkBallisticSolutes[chunkIndex];
        auto& chunkDrainedSolid = daytimeWorkspace.chunkDrainedSolid[chunkIndex];
        auto& chunkDrainedFluid = daytimeWorkspace.chunkDrainedFluidByRow[chunkIndex];
        auto& chunkDrainedSolutes = daytimeWorkspace.chunkDrainedSolutes[chunkIndex];
        StratifiedColumnSpanBucket updatedColumnSpans{};

        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
            const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
            const double attenuation =
                detail::computeCoseismicSpatialAttenuation(volume, eastIndex, northIndex, forcing);
            const double horizontalAcceleration = baseHorizontal * attenuation;
            const double verticalAcceleration = baseVertical * attenuation;
            const double launchEastAcceleration =
                hasSignedHorizontal ? (forcing.groundAccelerationEastMetersPerSecondSquared * attenuation)
                                    : horizontalAcceleration;
            const double launchNorthAcceleration =
                hasSignedHorizontal ? (forcing.groundAccelerationNorthMetersPerSecondSquared * attenuation) : 0.0;
            const double launchUpAcceleration = hasSignedVertical
                                                    ? (forcing.groundAccelerationUpMetersPerSecondSquared * attenuation)
                                                    : verticalAcceleration;
            const double dynamicShearMegapascals = baseDynamicShearMegapascals * attenuation;
            const double shearStrain = baseShearStrain * attenuation;

            updatedColumnSpans.clear();
            updatedColumnSpans.reserve((endOffset - beginOffset) + 1U);
            detail::MultiFluidDetachedDeposit pendingFloorTalus{};
            bool cascadeCollapseActive = false;
            bool columnMutated = false;
            std::size_t activeAirGapInsertionIndex = 0U;

            for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
                StratifiedColumnSpan span = volume.spans[spanIndex];
                const StratifiedSpanStressSummary& summary = stressSummaries[spanIndex];
                const bool startsDisconnectedBlock =
                    spanIndex == beginOffset ||
                    (span.bottomElevationMeters >
                     volume.spans[spanIndex - 1U].topElevationMeters + verticalContactToleranceMeters);
                if (startsDisconnectedBlock) {
                    detail::resetAirGapCollapseStateAndFlushTalus(
                        pendingFloorTalus, updatedColumnSpans, volume.basalElevationMeters, span.bottomElevationMeters,
                        catalog, chunkDrainedSolid, chunkDrainedFluid, chunkDrainedSolutes, cascadeCollapseActive,
                        activeAirGapInsertionIndex);
                }

                SolidMatrixPropertyRow blendedSolidScratch{};
                const SolidMatrixPropertyRow& solidRow =
                    resolveEffectiveSolidMatrixRow(span, catalog, blendedSolidScratch);
                const double gravityAmplification = 1.0 + (verticalAcceleration / gravity);
                const double seismicFlexural =
                    summary.flexuralTensileDemandMegapascals *
                        (gravityAmplification +
                         coseismicHorizontalFlexuralAmplificationFactor * (horizontalAcceleration / gravity)) +
                    dynamicShearMegapascals;
                const double seismicShear =
                    summary.shearStressDemandMegapascals * (gravityAmplification + (horizontalAcceleration / gravity)) +
                    dynamicShearMegapascals;

                const double accelerationExcess =
                    std::max(0.0, (std::hypot(horizontalAcceleration, verticalAcceleration) / damageThreshold) - 1.0);
                const double intactTensile = std::max(solidRow.uncementedTensileStrengthMegapascals +
                                                          static_cast<double>(span.cementationFraction) *
                                                              solidRow.cementedTensileStrengthMegapascals,
                                                      0.05);
                const double stressConcentration = 1.0 + (std::max(0.0, summary.compressiveStressMegapascals) +
                                                          std::min(seismicShear, 100.0 * intactTensile)) /
                                                             intactTensile;
                const double damageDelta = (accelerationExcess > 0.0)
                                               ? (std::max(0.0, forcing.damageAccumulationScale) *
                                                  (accelerationExcess + shearStrain * 1.0e3) * stressConcentration)
                                               : 0.0;
                const double currentDamage = static_cast<double>(span.brittleDamageFraction);
                const bool spanDamaged = (damageDelta > 0.0 && currentDamage < 1.0 &&
                                          std::clamp(currentDamage + damageDelta, 0.0, 1.0) > currentDamage);
                if (spanDamaged) {
                    span.brittleDamageFraction = static_cast<float>(std::clamp(currentDamage + damageDelta, 0.0, 1.0));
                    ++chunkFractured;
                    columnMutated = true;
                }

                const double updatedTensile =
                    computeEffectiveTensileStrengthMegapascals(solidRow, static_cast<double>(span.cementationFraction),
                                                               static_cast<double>(span.brittleDamageFraction));
                const double updatedShear = std::max(0.1, solidRow.shearToTensileStrengthRatio) * updatedTensile;
                if (!summary.isDirectlyGrounded &&
                    (seismicFlexural > updatedTensile || seismicShear > updatedShear || cascadeCollapseActive)) {
                    cascadeCollapseActive = true;
                    columnMutated = true;
                    ++chunkCollapsed;
                    if (forcing.emitCollapsedDebrisRecords) {
                        chunkDebris.push_back(detail::buildCollapsedDebrisRecord(
                            eastIndex, northIndex, span, cellAreaSquareMeters, launchEastAcceleration,
                            launchNorthAcceleration, launchUpAcceleration,
                            forcing.exportCollapsedMassToBallisticQueue));
                    }
                    if (forcing.exportCollapsedMassToBallisticQueue) {
                        const std::uint32_t fluidRow =
                            detail::clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex);
                        chunkBallisticSolid += span.solidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
                        chunkBallisticFluid[fluidRow] +=
                            span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
                        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount;
                             ++speciesIndex) {
                            chunkBallisticSolutes[speciesIndex] +=
                                span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] *
                                cellAreaSquareMeters;
                        }
                    } else {
                        detail::accumulateMultiFluidDetachedMatter(
                            pendingFloorTalus, span, span.solidMassKilogramsPerSquareMeter,
                            span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
                    }
                    continue;
                }

                if (spanDamaged) {
                    synchronizeSpanDerivedState(span, catalog);
                }
                if (pendingFloorTalus.hasAnyMass()) {
                    columnMutated = true;
                    const std::size_t insertIndex =
                        startsDisconnectedBlock ? updatedColumnSpans.size() : activeAirGapInsertionIndex;
                    const double ceilingCap = (insertIndex < updatedColumnSpans.size())
                                                  ? updatedColumnSpans[insertIndex].bottomElevationMeters
                                                  : span.bottomElevationMeters;
                    detail::depositMultiFluidTalusAtInsertionIndex(
                        pendingFloorTalus, updatedColumnSpans, insertIndex, volume.basalElevationMeters, ceilingCap,
                        catalog, chunkDrainedSolid, chunkDrainedFluid, chunkDrainedSolutes);
                    activeAirGapInsertionIndex += startsDisconnectedBlock ? 0U : 1U;
                }
                updatedColumnSpans.push_back(span);
            }

            if (pendingFloorTalus.hasAnyMass()) {
                columnMutated = true;
                detail::depositMultiFluidTalusAtInsertionIndex(
                    pendingFloorTalus, updatedColumnSpans, updatedColumnSpans.size(), volume.basalElevationMeters,
                    std::numeric_limits<double>::infinity(), catalog, chunkDrainedSolid, chunkDrainedFluid,
                    chunkDrainedSolutes);
            }
            if (columnMutated) {
                detail::canonicalizeColumnSpansWithPerRowDrain(updatedColumnSpans, catalog, chunkDrainedSolid,
                                                               chunkDrainedFluid, chunkDrainedSolutes);
            }
            continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                      updatedColumnSpans.asSpan());
        }
    });

    stratifiedContinuum::detail::packChunkedColumnSpansIntoVolume(continuumWorkspace.chunkedSpansArena, volume);
    detail::reduceCoseismicColumnOutputs(
        cellAreaSquareMeters, daytimeWorkspace.chunkCollapsedCounts, daytimeWorkspace.chunkFracturedCounts,
        daytimeWorkspace.debrisRecords, daytimeWorkspace.chunkBallisticSolid, daytimeWorkspace.chunkBallisticFluidByRow,
        daytimeWorkspace.chunkBallisticSolutes, daytimeWorkspace.chunkDrainedSolid,
        daytimeWorkspace.chunkDrainedFluidByRow, daytimeWorkspace.chunkDrainedSolutes, boundaryFluxesInOut,
        diagnosticsInOut);
    if (forcing.synchronizeCoupledSurfaceFlowBeds && diagnosticsInOut.collapsedSpanCount > 0U) {
        synchronizeSurfaceFlowBedElevations(volume, surfaceFlowTarget);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
