#include "stratified-continuum/fn/AdvanceUnsaturatedPercolation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/EvaluatePercolationTransferScales.hpp"
#include "stratified-continuum/fn/InternalPercolationFluxHelpers.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/PreparePercolationHydraulics.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::engine::stratifiedContinuum {

namespace {

void reducePhaseTransfers(std::span<const StratifiedInternalPhaseTransfers> chunkTransfers,
                          StratifiedInternalPhaseTransfers& phaseTransfersInOut) noexcept {
    world::CompensatedSum solidifiedFluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> solidifiedSoluteSums{};
    for (const StratifiedInternalPhaseTransfers& transfer : chunkTransfers) {
        world::accumulate(solidifiedFluidSum, transfer.solidifiedCarrierFluidMassKilograms);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(solidifiedSoluteSums[speciesIndex], transfer.solidifiedSoluteMassKilograms[speciesIndex]);
        }
    }
    phaseTransfersInOut.solidifiedCarrierFluidMassKilograms += world::combined(solidifiedFluidSum);
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        phaseTransfersInOut.solidifiedSoluteMassKilograms[speciesIndex] +=
            world::combined(solidifiedSoluteSums[speciesIndex]);
    }
}

template <typename SpanProcessor>
void runChunkedPercolationSweep(const StratifiedMatterVolume& volume, std::size_t columnCount,
                                core::WorkQueue* workQueue, detail::StratifiedContinuumStepWorkspace& workspace,
                                StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut,
                                SpanProcessor&& processSpan) {
    const std::size_t chunkCount = detail::computeFluxReductionChunkCount(columnCount);
    workspace.chunkBoundaryFluxes.assign(chunkCount, StratifiedVolumeBoundaryFluxes{});
    workspace.chunkPhaseTransfers.assign(chunkCount, StratifiedInternalPhaseTransfers{});

    detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * detail::deterministicFluxReductionChunkColumns;
        const std::size_t endColumn =
            std::min(columnCount, beginColumn + detail::deterministicFluxReductionChunkColumns);
        StratifiedVolumeBoundaryFluxes chunkFlux{};
        StratifiedInternalPhaseTransfers chunkTransfers{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
                 spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
                processSpan(columnIndex, spanIndex, chunkFlux, chunkTransfers);
            }
        }
        workspace.chunkBoundaryFluxes[chunkIndex] = chunkFlux;
        workspace.chunkPhaseTransfers[chunkIndex] = chunkTransfers;
    });
    detail::reduceColumnBoundaryFluxes(workspace.chunkBoundaryFluxes, boundaryFluxesInOut);
    reducePhaseTransfers(workspace.chunkPhaseTransfers, internalPhaseTransfersInOut);
}

void runSolidificationOnlySubstep(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                  const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                  StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                  StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    runChunkedPercolationSweep(
        volume, columnCount, parameters.workQueue, workspace, boundaryFluxesInOut, internalPhaseTransfersInOut,
        [&](std::size_t, std::size_t spanIndex, StratifiedVolumeBoundaryFluxes& chunkFlux,
            StratifiedInternalPhaseTransfers& chunkTransfers) {
            detail::applyPoreFluidThermalSolidification(volume.spans[spanIndex], catalog, substepDeltaSeconds,
                                                        cellAreaSquareMeters, chunkTransfers, chunkFlux);
            synchronizeSpanDerivedState(volume.spans[spanIndex], catalog);
        });
}

} // namespace

double computeAnalyticalLayeredDarcyFluxMetersPerSecond(
    double firstThicknessMeters, double firstPermeabilitySquareMeters, double secondThicknessMeters,
    double secondPermeabilitySquareMeters, double fluidDensityKilogramsPerCubicMeter,
    double dynamicViscosityPascalSeconds, double gravityMetersPerSecondSquared,
    double hydraulicHeadDropMeters) noexcept {
    const double harmonicPermeability = detail::computeSeriesHarmonicPermeabilitySquareMeters(
        firstThicknessMeters, firstPermeabilitySquareMeters, secondThicknessMeters, secondPermeabilitySquareMeters);
    const double totalThicknessMeters = firstThicknessMeters + secondThicknessMeters;
    if (harmonicPermeability <= 0.0 || totalThicknessMeters <= 0.0 || dynamicViscosityPascalSeconds <= 0.0) {
        return 0.0;
    }
    return (harmonicPermeability * fluidDensityKilogramsPerCubicMeter * gravityMetersPerSecondSquared /
            dynamicViscosityPascalSeconds) *
           (hydraulicHeadDropMeters / totalThicknessMeters);
}

void advanceUnsaturatedPercolationSubstep(StratifiedMatterVolume& volume,
                                          const StratifiedContinuumMaterialCatalog& catalog,
                                          const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                          StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                          StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t spanCount = volume.spans.size();
    if (columnCount == 0U || spanCount == 0U || substepDeltaSeconds <= 0.0) {
        return;
    }
    if (!parameters.enablePercolationAndImbibition) {
        if (parameters.enablePoreFluidSolidification) {
            runSolidificationOnlySubstep(volume, catalog, parameters, substepDeltaSeconds, boundaryFluxesInOut,
                                         internalPhaseTransfersInOut);
        }
        return;
    }

    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    workspace.hydraulics.assign(spanCount, detail::PreparedSpanHydraulics{});
    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        detail::prepareColumnPercolationHydraulics(columnIndex, volume, catalog, parameters, workspace.hydraulics);
    });

    detail::selectAcceptedCarrierRowsAndTransferScales(volume, workspace.hydraulics, catalog, parameters,
                                                       substepDeltaSeconds, workspace.acceptedCarrierRowForSpan,
                                                       workspace.donorScaleFactors, workspace.receiverScaleFactors);

    workspace.nextSpans.assign(volume.spans.begin(), volume.spans.end());
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;

    runChunkedPercolationSweep(
        volume, columnCount, parameters.workQueue, workspace, boundaryFluxesInOut, internalPhaseTransfersInOut,
        [&](std::size_t columnIndex, std::size_t spanIndex, StratifiedVolumeBoundaryFluxes& chunkFlux,
            StratifiedInternalPhaseTransfers& chunkTransfers) {
            const StratifiedColumnSpan& oldSpan = volume.spans[spanIndex];
            StratifiedColumnSpan& updatedSpan = workspace.nextSpans[spanIndex];
            const detail::PreparedSpanHydraulics& state = workspace.hydraulics[spanIndex];
            if (state.isIsolatedDry) {
                return;
            }
            double deltaFluidMass = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> deltaSoluteMass{};

            double rawRechargeVolume = 0.0;
            double rawRechargeMass = 0.0;
            double rawSeepage = 0.0;
            double rawEvaporation = 0.0;
            detail::computeSpanRawBoundaryRates(spanIndex, volume, state, catalog, parameters, substepDeltaSeconds,
                                                rawRechargeVolume, rawRechargeMass, rawSeepage, rawEvaporation);
            const bool acceptRecharge =
                parameters.topSurfaceRechargeCarrierFluidRowIndex == workspace.acceptedCarrierRowForSpan[spanIndex];
            const double acceptedRechargeMass =
                acceptRecharge ? (rawRechargeMass * workspace.receiverScaleFactors[spanIndex]) : 0.0;
            const double acceptedRechargeVolume =
                acceptRecharge ? (rawRechargeVolume * workspace.receiverScaleFactors[spanIndex]) : 0.0;
            const double acceptedSeepage = rawSeepage * workspace.donorScaleFactors[spanIndex];
            const double acceptedEvaporation = rawEvaporation * workspace.donorScaleFactors[spanIndex];
            if (acceptedRechargeMass > 0.0) {
                deltaFluidMass += acceptedRechargeMass;
                chunkFlux.rechargeInflowCarrierFluidMassKilograms += acceptedRechargeMass * cellAreaSquareMeters;
                const auto& rechargeSolutes = parameters.topSurfaceRechargeSoluteConcentrationsKilogramsPerCubicMeter;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    const double soluteAdded = std::max(0.0, rechargeSolutes[speciesIndex]) * acceptedRechargeVolume;
                    deltaSoluteMass[speciesIndex] += soluteAdded;
                    chunkFlux.rechargeInflowSoluteMassKilograms[speciesIndex] += soluteAdded * cellAreaSquareMeters;
                }
            }
            if (acceptedSeepage > 0.0) {
                deltaFluidMass -= acceptedSeepage;
                chunkFlux.seepageOutflowCarrierFluidMassKilograms += acceptedSeepage * cellAreaSquareMeters;
                const double seepageFraction =
                    state.availableFluidMassKilogramsPerSquareMeter > 0.0
                        ? std::clamp(acceptedSeepage / state.availableFluidMassKilogramsPerSquareMeter, 0.0, 1.0)
                        : 0.0;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    const double soluteOut =
                        oldSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * seepageFraction;
                    deltaSoluteMass[speciesIndex] -= soluteOut;
                    chunkFlux.seepageOutflowSoluteMassKilograms[speciesIndex] += soluteOut * cellAreaSquareMeters;
                }
            }
            if (acceptedEvaporation > 0.0) {
                deltaFluidMass -= acceptedEvaporation;
                chunkFlux.evaporatedCarrierFluidMassKilograms += acceptedEvaporation * cellAreaSquareMeters;
            }
            detail::visitCanonicalSpanContacts(
                columnIndex, spanIndex, volume,
                [&](std::size_t neighborSpanIndex, double centerDistanceMeters, double areaRatio, bool isVertical) {
                    const auto contact = detail::evaluateSymmetricSpanContactTransfer(
                        spanIndex, neighborSpanIndex, centerDistanceMeters, areaRatio, isVertical, substepDeltaSeconds,
                        volume.spans, workspace.hydraulics, catalog);
                    if (contact.rawFluidMassTransferKilogramsPerSquareMeter <= 0.0 ||
                        contact.donorCarrierFluidRowIndex !=
                            workspace.acceptedCarrierRowForSpan[contact.receiverSpanIndex]) {
                        return;
                    }
                    const double acceptedMass = contact.rawFluidMassTransferKilogramsPerSquareMeter *
                                                std::min(workspace.donorScaleFactors[contact.donorSpanIndex],
                                                         workspace.receiverScaleFactors[contact.receiverSpanIndex]);
                    if (acceptedMass <= 0.0) {
                        return;
                    }
                    const bool isDonor = (contact.donorSpanIndex == spanIndex);
                    deltaFluidMass += isDonor ? -acceptedMass : acceptedMass;
                    const std::size_t sourceSpanIndex = isDonor ? spanIndex : contact.donorSpanIndex;
                    detail::accumulateSoluteAdvection(
                        acceptedMass, workspace.hydraulics[sourceSpanIndex].availableFluidMassKilogramsPerSquareMeter,
                        volume.spans[sourceSpanIndex].poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter,
                        deltaSoluteMass, isDonor ? -1.0 : 1.0);
                });
            bool spanMutated = (deltaFluidMass != 0.0);
            if (state.isEffectivelyDry && deltaFluidMass > 0.0) {
                updatedSpan.carrierFluidPropertyRowIndex = workspace.acceptedCarrierRowForSpan[spanIndex];
            }
            if (deltaFluidMass != 0.0) {
                updatedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
                    std::max(0.0, oldSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter + deltaFluidMass);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    updatedSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
                        std::max(0.0, oldSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +
                                          deltaSoluteMass[speciesIndex]);
                }
            }
            if (parameters.enableFixedBasalFluidTable &&
                state.midpointElevationMeters <= parameters.fixedBasalFluidTableElevationMeters) {
                detail::applyFixedBasalFluidTableBoundary(updatedSpan, state, catalog, cellAreaSquareMeters, chunkFlux);
                spanMutated = true;
            }
            if (parameters.enablePoreFluidSolidification &&
                updatedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter > 0.0) {
                detail::applyPoreFluidThermalSolidification(updatedSpan, catalog, substepDeltaSeconds,
                                                            cellAreaSquareMeters, chunkTransfers, chunkFlux);
                spanMutated = true;
            }
            if (spanMutated) {
                synchronizeSpanDerivedState(updatedSpan, catalog);
            }
        });

    volume.spans.swap(workspace.nextSpans);
}

} // namespace derivean::engine::stratifiedContinuum
