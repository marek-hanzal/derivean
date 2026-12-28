#include "stratified-daytime-coupling/fn/PorePressureSlopeInstability.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalWeatheringCollapseHelpers.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalAerodynamicDeflationHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalColumnDepositFinalizer.hpp"
#include "stratified-daytime-coupling/fn/InternalSlopeInstabilityRoutingHelpers.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void applyPorePressureSlopeInstability(StratifiedMatterVolume& volume,
                                       const StratifiedContinuumMaterialCatalog& catalog,
                                       CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                       const SlopeInstabilityParameters& parameters,
                                       const CoseismicLoadingForcing* coseismicForcing, core::WorkQueue* workQueue,
                                       CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                       SlopeInstabilityDiagnostics& diagnosticsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (!parameters.enableSlopeInstability || columnCount == 0U || volume.spans.empty()) {
        return;
    }

    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double gravity = catalog.surfaceGravityMetersPerSecondSquared;
    const bool hasSeismic = coseismicForcing != nullptr && coseismicForcing->enableCoseismicLoading &&
                            (coseismicForcing->peakGroundAccelerationHorizontalMetersPerSecondSquared > 0.0 ||
                             coseismicForcing->peakGroundAccelerationVerticalMetersPerSecondSquared > 0.0);

    std::vector<double> preSlideTopElevations(columnCount, volume.basalElevationMeters);
    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        preSlideTopElevations[columnIndex] = computeStratifiedColumnTopElevationMeters(volume, columnIndex);
    });

    std::vector<std::vector<StratifiedColumnSpan>> survivingSpansByColumn(columnCount);
    std::vector<detail::LandslideRoutedParcel> routedParcels(columnCount);
    std::vector<double> minimumFactorByColumn(columnCount, std::numeric_limits<double>::infinity());

    // Phase 1: Parallel Iverson (2000) factor-of-safety evaluation, detachment, and downslope runout tracing.
    stratifiedContinuum::detail::runDeterministicIndexBatch(columnCount, workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        survivingSpansByColumn[columnIndex].assign(volume.spans.begin() + static_cast<std::ptrdiff_t>(beginOffset),
                                                   volume.spans.begin() + static_cast<std::ptrdiff_t>(endOffset));
        const std::size_t localCount = endOffset - beginOffset;
        if (localCount < 2U) {
            return;
        }

        const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
        const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
        const double attenuation =
            hasSeismic ? detail::computeCoseismicSpatialAttenuation(volume, eastIndex, northIndex, *coseismicForcing)
                       : 0.0;
        const double seismicHorizontal =
            hasSeismic
                ? std::max(0.0, coseismicForcing->peakGroundAccelerationHorizontalMetersPerSecondSquared) * attenuation
                : 0.0;
        const double seismicVertical =
            hasSeismic
                ? std::max(0.0, coseismicForcing->peakGroundAccelerationVerticalMetersPerSecondSquared) * attenuation
                : 0.0;

        std::size_t failingLocalStart = localCount;
        double failingRunoutFriction = 0.35;
        for (std::size_t localIndex = 1U; localIndex < localCount; ++localIndex) {
            const StratifiedColumnSpan& basalSpan = volume.spans[beginOffset + localIndex];
            const StratifiedColumnSpan& underlyingSpan = volume.spans[beginOffset + localIndex - 1U];
            if (basalSpan.bottomElevationMeters > underlyingSpan.topElevationMeters + verticalContactToleranceMeters) {
                continue;
            }
            std::size_t stackEndLocal = localIndex + 1U;
            double stackArealMass =
                stratifiedContinuum::detail::computeSpanTotalArealMassKilogramsPerSquareMeter(basalSpan);
            while (stackEndLocal < localCount && volume.spans[beginOffset + stackEndLocal].bottomElevationMeters <=
                                                     volume.spans[beginOffset + stackEndLocal - 1U].topElevationMeters +
                                                         verticalContactToleranceMeters) {
                stackArealMass += stratifiedContinuum::detail::computeSpanTotalArealMassKilogramsPerSquareMeter(
                    volume.spans[beginOffset + stackEndLocal]);
                ++stackEndLocal;
            }
            const double stackTopMeters = volume.spans[beginOffset + stackEndLocal - 1U].topElevationMeters;
            const double slopeTangent = detail::computeBasalSlipSlopeTangent(
                volume, columnIndex, underlyingSpan.materialPropertyRowIndex, basalSpan.bottomElevationMeters,
                stackTopMeters, preSlideTopElevations);
            if (slopeTangent < parameters.minimumSlipDipTangent) {
                continue;
            }

            const double slopeAngleRadians = std::atan(slopeTangent);
            const double verticalThickness =
                std::max(stackTopMeters - basalSpan.bottomElevationMeters, minimumSpanThicknessMeters);
            const double bulkDensity = stackArealMass / verticalThickness;
            const auto& solidRow = resolveSolidMaterialRow(catalog, basalSpan.materialPropertyRowIndex);
            const auto& fluidRow = resolveCarrierFluidRow(catalog, basalSpan.poreFluid.carrierFluidPropertyRowIndex);
            const double effectiveCohesionPascals = std::clamp(basalSpan.cementationFraction, 0.0, 1.0) *
                                                    (1.0 - std::clamp(basalSpan.brittleDamageFraction, 0.0, 1.0)) *
                                                    std::max(0.0, solidRow.cementedTensileStrengthMegapascals) *
                                                    std::max(0.1, solidRow.shearToTensileStrengthRatio) *
                                                    pascalsPerMegapascal *
                                                    std::max(0.0, parameters.beddingCohesionCouplingFactor);
            const double frictionTangent = computeDataDrivenInternalFrictionTangent(
                solidRow, basalSpan.brittleDamageFraction, parameters.internalFrictionAngleOverrideRadians);
            const double factorOfSafety = computeIversonSlopeFactorOfSafety(
                effectiveCohesionPascals, bulkDensity, fluidRow.fluidDensityKilogramsPerCubicMeter,
                basalSpan.poreFluid.saturationFraction, gravity, verticalThickness * std::cos(slopeAngleRadians),
                slopeAngleRadians, frictionTangent,
                seismicVertical * std::cos(slopeAngleRadians) + seismicHorizontal * std::sin(slopeAngleRadians),
                seismicHorizontal * std::cos(slopeAngleRadians));
            minimumFactorByColumn[columnIndex] = std::min(minimumFactorByColumn[columnIndex], factorOfSafety);

            if (factorOfSafety < 1.0) {
                failingLocalStart = localIndex;
                const double buoyancyRelief =
                    std::clamp(0.85 * basalSpan.poreFluid.saturationFraction *
                                   (fluidRow.fluidDensityKilogramsPerCubicMeter / std::max(bulkDensity, 1.0)),
                               0.0, 0.85);
                failingRunoutFriction =
                    std::max(0.08, kineticRunoutFrictionRatio * (1.0 - buoyancyRelief) * frictionTangent);
                break;
            }
        }
        if (failingLocalStart >= localCount) {
            return;
        }
        detail::LandslideRoutedParcel parcel{};
        parcel.active = true;
        for (std::size_t localIndex = failingLocalStart; localIndex < localCount; ++localIndex) {
            const StratifiedColumnSpan& detachedSpan = volume.spans[beginOffset + localIndex];
            stratifiedContinuum::detail::accumulateDetachedMatter(
                parcel.deposit, detachedSpan, detachedSpan.solidMassKilogramsPerSquareMeter,
                detachedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter,
                detachedSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter);
        }
        survivingSpansByColumn[columnIndex].resize(failingLocalStart);
        detail::routeDetachedParcelDownslope(columnIndex, volume, preSlideTopElevations, failingRunoutFriction,
                                             parameters.maximumRunoutSteps, parcel);
        routedParcels[columnIndex] = parcel;
    });

    // Phase 2: Deterministic index-ordered gather of incoming deposits and valley-floor debris deposition.
    std::vector<stratifiedContinuum::detail::DetachedTalusDeposit> incomingByColumn(columnCount);
    std::vector<std::uint8_t> columnTouched(columnCount, 0U);
    world::CompensatedSum movedSolidSum{};
    world::CompensatedSum exportedSolidSum{};
    world::CompensatedSum exportedFluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> exportedSoluteSums{};
    std::uint64_t detachedColumns = 0U;

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        diagnosticsInOut.minimumFactorOfSafety =
            std::min(diagnosticsInOut.minimumFactorOfSafety, minimumFactorByColumn[columnIndex]);
        const auto& parcel = routedParcels[columnIndex];
        if (!parcel.active) {
            continue;
        }
        ++detachedColumns;
        columnTouched[columnIndex] = 1U;
        world::accumulate(movedSolidSum, parcel.deposit.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
        if (parcel.exportedOffTile) {
            world::accumulate(exportedSolidSum,
                              parcel.deposit.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
            world::accumulate(exportedFluidSum,
                              parcel.deposit.carrierFluidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(exportedSoluteSums[speciesIndex],
                                  parcel.deposit.soluteMassPerAreaKilogramsPerSquareMeter[speciesIndex] *
                                      cellAreaSquareMeters);
            }
            continue;
        }
        if (parcel.hasSecondaryDestination) {
            const auto halfDeposit = detail::scaleDetachedDeposit(parcel.deposit, 0.5);
            columnTouched[parcel.primaryDestinationColumnIndex] = 1U;
            columnTouched[parcel.secondaryDestinationColumnIndex] = 1U;
            detail::mergeDetachedDeposits(incomingByColumn[parcel.primaryDestinationColumnIndex], halfDeposit);
            detail::mergeDetachedDeposits(incomingByColumn[parcel.secondaryDestinationColumnIndex], halfDeposit);
        } else {
            columnTouched[parcel.primaryDestinationColumnIndex] = 1U;
            detail::mergeDetachedDeposits(incomingByColumn[parcel.primaryDestinationColumnIndex], parcel.deposit);
        }
    }
    if (detachedColumns == 0U) {
        return;
    }

    const auto finalized = detail::finalizeTouchedColumnDepositsAndPack(volume, catalog, survivingSpansByColumn,
                                                                        &incomingByColumn, columnTouched, workQueue);
    boundaryFluxesInOut.landslideExportSolidMassKilograms +=
        world::combined(exportedSolidSum) + finalized.drainedSolidMassKilograms;
    boundaryFluxesInOut.landslideExportCarrierFluidMassKilograms += world::combined(exportedFluidSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.landslideExportSoluteMassKilograms[speciesIndex] +=
            world::combined(exportedSoluteSums[speciesIndex]);
    }
    detail::appendDrainedFluidAndSolutesToExternalSeepage(boundaryFluxesInOut, finalized);
    diagnosticsInOut.detachedColumnCount += detachedColumns;
    diagnosticsInOut.movedSolidMassKilograms += world::combined(movedSolidSum);

    if (parameters.synchronizeCoupledSurfaceFlowBeds) {
        synchronizeSurfaceFlowBedElevations(volume, surfaceFlowTarget);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
