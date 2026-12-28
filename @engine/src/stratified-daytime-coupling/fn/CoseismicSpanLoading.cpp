#include "stratified-daytime-coupling/fn/CoseismicSpanLoading.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalCoseismicLoadingHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalSlopeInstabilityRoutingHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

CoseismicLoadingForcing makeCoseismicForcingFromGroundMotion(
    const seismicMechanics::SeismicGroundMotionSample& groundMotionSample, double coseismicShearStrain,
    bool exportCollapsedMassToBallisticQueue) noexcept {
    CoseismicLoadingForcing forcing{};
    const double horizontalFromVector = std::hypot(groundMotionSample.accelerationChartMetersPerSecondSquared.x,
                                                   groundMotionSample.accelerationChartMetersPerSecondSquared.z);
    const double horizontalPeak =
        std::max(horizontalFromVector, std::max(0.0, groundMotionSample.peakGroundAccelerationMetersPerSecondSquared));
    const double verticalPeak = std::abs(groundMotionSample.accelerationChartMetersPerSecondSquared.y);
    const double dynamicShear = std::max(0.0, groundMotionSample.dynamicShearStressPascals);
    const double shearStrain = std::max(0.0, coseismicShearStrain);

    forcing.enableCoseismicLoading =
        (horizontalPeak > 0.0 || verticalPeak > 0.0 || dynamicShear > 0.0 || shearStrain > 0.0);
    forcing.peakGroundAccelerationHorizontalMetersPerSecondSquared = horizontalPeak;
    forcing.peakGroundAccelerationVerticalMetersPerSecondSquared = verticalPeak;
    forcing.dynamicShearStressPascals = dynamicShear;
    forcing.coseismicShearStrain = shearStrain;
    forcing.exportCollapsedMassToBallisticQueue = exportCollapsedMassToBallisticQueue;
    return forcing;
}

void applyCoseismicSpanLoading(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                               CoupledSurfaceFlowTarget* surfaceFlowTarget, const CoseismicLoadingForcing& forcing,
                               core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                               CoseismicSpanLoadingDiagnostics& diagnosticsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const double baseHorizontal = std::max(0.0, forcing.peakGroundAccelerationHorizontalMetersPerSecondSquared);
    const double baseVertical = std::max(0.0, forcing.peakGroundAccelerationVerticalMetersPerSecondSquared);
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

    std::vector<std::vector<StratifiedColumnSpan>> updatedColumns(columnCount);
    std::vector<std::vector<CollapsedDebrisRecord>> columnDebrisRecords(columnCount);
    std::vector<std::uint64_t> collapsedByColumn(columnCount, 0U);
    std::vector<std::uint64_t> fracturedByColumn(columnCount, 0U);
    std::vector<double> ballisticSolidByColumn(columnCount, 0.0);
    std::vector<double> ballisticFluidByColumn(columnCount, 0.0);
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> ballisticSolutesByColumn(columnCount);
    std::vector<double> drainedSolidByColumn(columnCount, 0.0);
    std::vector<double> drainedFluidByColumn(columnCount, 0.0);
    std::vector<std::array<double, maximumReactiveSoluteSpeciesCount>> drainedSolutesByColumn(columnCount);

    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
        const double attenuation = detail::computeCoseismicSpatialAttenuation(volume, eastIndex, northIndex, forcing);
        const double horizontalAcceleration = baseHorizontal * attenuation;
        const double verticalAcceleration = baseVertical * attenuation;
        const double dynamicShearMegapascals = baseDynamicShearMegapascals * attenuation;
        const double shearStrain = baseShearStrain * attenuation;

        auto& updatedColumnSpans = updatedColumns[columnIndex];
        updatedColumnSpans.reserve((endOffset - beginOffset) + 1U);
        stratifiedContinuum::detail::DetachedTalusDeposit pendingFloorTalus{};
        bool cascadeCollapseActive = false;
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
                    catalog, drainedSolidByColumn[columnIndex], drainedFluidByColumn[columnIndex],
                    drainedSolutesByColumn[columnIndex], cascadeCollapseActive, activeAirGapInsertionIndex);
            }

            const auto& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
            const double seismicFlexural =
                summary.flexuralTensileDemandMegapascals *
                    (1.0 + (verticalAcceleration / gravity) +
                     coseismicHorizontalFlexuralAmplificationFactor * (horizontalAcceleration / gravity)) +
                dynamicShearMegapascals;
            const double seismicShear = summary.shearStressDemandMegapascals * (1.0 + (verticalAcceleration / gravity) +
                                                                                (horizontalAcceleration / gravity)) +
                                        dynamicShearMegapascals;

            const double accelerationExcess =
                std::max(0.0, (std::hypot(horizontalAcceleration, verticalAcceleration) / damageThreshold) - 1.0);
            const double intactTensile =
                std::max(solidRow.uncementedTensileStrengthMegapascals +
                             span.cementationFraction * solidRow.cementedTensileStrengthMegapascals,
                         0.05);
            const double stressConcentration = 1.0 + (std::max(0.0, summary.compressiveStressMegapascals) +
                                                      std::min(seismicShear, 100.0 * intactTensile)) /
                                                         intactTensile;
            const double damageDelta = std::max(0.0, forcing.damageAccumulationScale) *
                                       (accelerationExcess + shearStrain * 1.0e3) * stressConcentration;
            if (damageDelta > 0.0 && span.brittleDamageFraction < 1.0) {
                const double updatedDamage = std::clamp(span.brittleDamageFraction + damageDelta, 0.0, 1.0);
                if (updatedDamage > span.brittleDamageFraction) {
                    span.brittleDamageFraction = updatedDamage;
                    ++fracturedByColumn[columnIndex];
                }
            }

            const double updatedTensile = computeEffectiveTensileStrengthMegapascals(solidRow, span.cementationFraction,
                                                                                     span.brittleDamageFraction);
            const double updatedShear = std::max(0.1, solidRow.shearToTensileStrengthRatio) * updatedTensile;
            if (!summary.isDirectlyGrounded &&
                (seismicFlexural > updatedTensile || seismicShear > updatedShear || cascadeCollapseActive)) {
                cascadeCollapseActive = true;
                ++collapsedByColumn[columnIndex];
                if (forcing.emitCollapsedDebrisRecords) {
                    columnDebrisRecords[columnIndex].push_back(detail::buildCollapsedDebrisRecord(
                        eastIndex, northIndex, span, cellAreaSquareMeters, horizontalAcceleration, verticalAcceleration,
                        forcing.exportCollapsedMassToBallisticQueue));
                }
                if (forcing.exportCollapsedMassToBallisticQueue) {
                    ballisticSolidByColumn[columnIndex] += span.solidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
                    ballisticFluidByColumn[columnIndex] +=
                        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * cellAreaSquareMeters;
                    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount;
                         ++speciesIndex) {
                        ballisticSolutesByColumn[columnIndex][speciesIndex] +=
                            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] *
                            cellAreaSquareMeters;
                    }
                } else {
                    stratifiedContinuum::detail::accumulateDetachedMatter(
                        pendingFloorTalus, span, span.solidMassKilogramsPerSquareMeter,
                        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
                }
                continue;
            }

            synchronizeSpanDerivedState(span, catalog);
            if (pendingFloorTalus.hasAnyMass()) {
                const std::size_t insertIndex =
                    startsDisconnectedBlock ? updatedColumnSpans.size() : activeAirGapInsertionIndex;
                const double ceilingCap = (insertIndex < updatedColumnSpans.size())
                                              ? updatedColumnSpans[insertIndex].bottomElevationMeters
                                              : span.bottomElevationMeters;
                stratifiedContinuum::detail::depositTalusAtInsertionIndex(
                    pendingFloorTalus, updatedColumnSpans, insertIndex, volume.basalElevationMeters, ceilingCap,
                    catalog, drainedSolidByColumn[columnIndex], drainedFluidByColumn[columnIndex],
                    drainedSolutesByColumn[columnIndex]);
                if (!startsDisconnectedBlock) {
                    ++activeAirGapInsertionIndex;
                }
            }
            updatedColumnSpans.push_back(span);
        }

        if (pendingFloorTalus.hasAnyMass()) {
            stratifiedContinuum::detail::depositTalusAtInsertionIndex(
                pendingFloorTalus, updatedColumnSpans, updatedColumnSpans.size(), volume.basalElevationMeters,
                std::numeric_limits<double>::infinity(), catalog, drainedSolidByColumn[columnIndex],
                drainedFluidByColumn[columnIndex], drainedSolutesByColumn[columnIndex]);
        }
        canonicalizeColumnSpans(updatedColumnSpans, catalog, drainedSolidByColumn[columnIndex],
                                drainedFluidByColumn[columnIndex], drainedSolutesByColumn[columnIndex]);
    });

    stratifiedContinuum::detail::packCanonicalColumnSpansIntoVolume(updatedColumns, volume);

    world::CompensatedSum ballisticSolidSum{};
    world::CompensatedSum ballisticFluidSum{};
    world::CompensatedSum drainedSolidSum{};
    world::CompensatedSum drainedFluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> ballisticSoluteSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> drainedSoluteSums{};
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        diagnosticsInOut.collapsedSpanCount += collapsedByColumn[columnIndex];
        diagnosticsInOut.fracturedSpanCount += fracturedByColumn[columnIndex];
        for (const auto& record : columnDebrisRecords[columnIndex]) {
            diagnosticsInOut.collapsedDebrisRecords.push_back(record);
        }
        world::accumulate(ballisticSolidSum, ballisticSolidByColumn[columnIndex]);
        world::accumulate(ballisticFluidSum, ballisticFluidByColumn[columnIndex]);
        world::accumulate(drainedSolidSum, drainedSolidByColumn[columnIndex] * cellAreaSquareMeters);
        world::accumulate(drainedFluidSum, drainedFluidByColumn[columnIndex] * cellAreaSquareMeters);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(ballisticSoluteSums[speciesIndex], ballisticSolutesByColumn[columnIndex][speciesIndex]);
            world::accumulate(drainedSoluteSums[speciesIndex],
                              drainedSolutesByColumn[columnIndex][speciesIndex] * cellAreaSquareMeters);
        }
    }

    boundaryFluxesInOut.ballisticExportSolidMassKilograms += world::combined(ballisticSolidSum);
    boundaryFluxesInOut.ballisticExportCarrierFluidMassKilograms += world::combined(ballisticFluidSum);
    boundaryFluxesInOut.weatheredExportSolidMassKilograms += world::combined(drainedSolidSum);
    boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += world::combined(drainedFluidSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.ballisticExportSoluteMassKilograms[speciesIndex] +=
            world::combined(ballisticSoluteSums[speciesIndex]);
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(drainedSoluteSums[speciesIndex]);
    }
    if (forcing.synchronizeCoupledSurfaceFlowBeds && diagnosticsInOut.collapsedSpanCount > 0U) {
        synchronizeSurfaceFlowBedElevations(volume, surfaceFlowTarget);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
