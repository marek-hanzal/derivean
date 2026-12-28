#include "stratified-continuum/fn/AdvanceUnsaturatedPercolation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/EvaluatePercolationTransferScales.hpp"
#include "stratified-continuum/fn/InternalPercolationFluxHelpers.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/PreparePercolationHydraulics.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

namespace {

void reducePhaseTransfers(const std::vector<StratifiedInternalPhaseTransfers>& columnTransfers,
                          StratifiedInternalPhaseTransfers& phaseTransfersInOut) noexcept {
    world::CompensatedSum solidifiedFluidSum{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> solidifiedSoluteSums{};
    for (const StratifiedInternalPhaseTransfers& transfer : columnTransfers) {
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

void runSolidificationOnlySubstep(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                  const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                  StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                  StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    std::vector<StratifiedVolumeBoundaryFluxes> columnFluxes(columnCount);
    std::vector<StratifiedInternalPhaseTransfers> columnTransfers(columnCount);
    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
             spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
            detail::applyPoreFluidThermalSolidification(volume.spans[spanIndex], catalog, substepDeltaSeconds,
                                                        cellAreaSquareMeters, columnTransfers[columnIndex],
                                                        columnFluxes[columnIndex]);
            synchronizeSpanDerivedState(volume.spans[spanIndex], catalog);
        }
    });
    detail::reduceColumnBoundaryFluxes(columnFluxes, boundaryFluxesInOut);
    reducePhaseTransfers(columnTransfers, internalPhaseTransfersInOut);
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

    std::vector<detail::PreparedSpanHydraulics> hydraulics(spanCount);
    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        detail::prepareColumnPercolationHydraulics(columnIndex, volume, catalog, parameters, hydraulics);
    });

    std::vector<std::uint32_t> acceptedCarrierRowForSpan;
    std::vector<double> donorScaleFactors;
    std::vector<double> receiverScaleFactors;
    detail::selectAcceptedCarrierRowsAndTransferScales(volume, hydraulics, catalog, parameters, substepDeltaSeconds,
                                                       acceptedCarrierRowForSpan, donorScaleFactors,
                                                       receiverScaleFactors);

    std::vector<StratifiedColumnSpan> nextSpans = volume.spans;
    std::vector<StratifiedVolumeBoundaryFluxes> columnFluxes(columnCount);
    std::vector<StratifiedInternalPhaseTransfers> columnTransfers(columnCount);
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        StratifiedVolumeBoundaryFluxes localFlux{};
        StratifiedInternalPhaseTransfers localTransfers{};

        for (std::size_t spanIndex = volume.columnSpanOffsets[columnIndex];
             spanIndex < volume.columnSpanOffsets[columnIndex + 1U]; ++spanIndex) {
            const StratifiedColumnSpan& oldSpan = volume.spans[spanIndex];
            StratifiedColumnSpan& updatedSpan = nextSpans[spanIndex];
            const detail::PreparedSpanHydraulics& state = hydraulics[spanIndex];
            double deltaFluidMass = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> deltaSoluteMass{};

            double rawRechargeVolume = 0.0;
            double rawRechargeMass = 0.0;
            double rawSeepage = 0.0;
            double rawEvaporation = 0.0;
            detail::computeSpanRawBoundaryRates(spanIndex, volume, state, catalog, parameters, substepDeltaSeconds,
                                                rawRechargeVolume, rawRechargeMass, rawSeepage, rawEvaporation);

            const bool acceptRecharge =
                (parameters.topSurfaceRechargeCarrierFluidRowIndex == acceptedCarrierRowForSpan[spanIndex]);
            const double acceptedRechargeMass =
                acceptRecharge ? (rawRechargeMass * receiverScaleFactors[spanIndex]) : 0.0;
            const double acceptedRechargeVolume =
                acceptRecharge ? (rawRechargeVolume * receiverScaleFactors[spanIndex]) : 0.0;
            const double acceptedSeepage = rawSeepage * donorScaleFactors[spanIndex];
            const double acceptedEvaporation = rawEvaporation * donorScaleFactors[spanIndex];

            if (acceptedRechargeMass > 0.0) {
                deltaFluidMass += acceptedRechargeMass;
                localFlux.rechargeInflowCarrierFluidMassKilograms += acceptedRechargeMass * cellAreaSquareMeters;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    const double soluteAdded =
                        std::max(
                            0.0,
                            parameters.topSurfaceRechargeSoluteConcentrationsKilogramsPerCubicMeter[speciesIndex]) *
                        acceptedRechargeVolume;
                    deltaSoluteMass[speciesIndex] += soluteAdded;
                    localFlux.rechargeInflowSoluteMassKilograms[speciesIndex] += soluteAdded * cellAreaSquareMeters;
                }
            }
            if (acceptedSeepage > 0.0) {
                deltaFluidMass -= acceptedSeepage;
                localFlux.seepageOutflowCarrierFluidMassKilograms += acceptedSeepage * cellAreaSquareMeters;
                const double seepageFraction =
                    state.availableFluidMassKilogramsPerSquareMeter > 0.0
                        ? std::clamp(acceptedSeepage / state.availableFluidMassKilogramsPerSquareMeter, 0.0, 1.0)
                        : 0.0;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    const double soluteOut =
                        oldSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * seepageFraction;
                    deltaSoluteMass[speciesIndex] -= soluteOut;
                    localFlux.seepageOutflowSoluteMassKilograms[speciesIndex] += soluteOut * cellAreaSquareMeters;
                }
            }
            if (acceptedEvaporation > 0.0) {
                deltaFluidMass -= acceptedEvaporation;
                localFlux.evaporatedCarrierFluidMassKilograms += acceptedEvaporation * cellAreaSquareMeters;
            }

            detail::visitCanonicalSpanContacts(
                columnIndex, spanIndex, volume,
                [&](std::size_t neighborSpanIndex, double centerDistanceMeters, double areaRatio, bool isVertical) {
                    const detail::SymmetricContactTransfer contact = detail::evaluateSymmetricSpanContactTransfer(
                        spanIndex, neighborSpanIndex, centerDistanceMeters, areaRatio, isVertical, substepDeltaSeconds,
                        volume.spans, hydraulics, catalog);
                    if (contact.rawFluidMassTransferKilogramsPerSquareMeter <= 0.0 ||
                        contact.donorCarrierFluidRowIndex != acceptedCarrierRowForSpan[contact.receiverSpanIndex]) {
                        return;
                    }
                    const double acceptedMass = contact.rawFluidMassTransferKilogramsPerSquareMeter *
                                                std::min(donorScaleFactors[contact.donorSpanIndex],
                                                         receiverScaleFactors[contact.receiverSpanIndex]);
                    if (acceptedMass <= 0.0) {
                        return;
                    }
                    if (contact.donorSpanIndex == spanIndex) {
                        deltaFluidMass -= acceptedMass;
                        detail::accumulateSoluteAdvection(acceptedMass, state.availableFluidMassKilogramsPerSquareMeter,
                                                          oldSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter,
                                                          deltaSoluteMass, -1.0);
                    } else if (contact.receiverSpanIndex == spanIndex) {
                        deltaFluidMass += acceptedMass;
                        detail::accumulateSoluteAdvection(
                            acceptedMass, hydraulics[contact.donorSpanIndex].availableFluidMassKilogramsPerSquareMeter,
                            volume.spans[contact.donorSpanIndex].poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter,
                            deltaSoluteMass, 1.0);
                    }
                });

            if (state.isEffectivelyDry && deltaFluidMass > 0.0) {
                updatedSpan.poreFluid.carrierFluidPropertyRowIndex = acceptedCarrierRowForSpan[spanIndex];
            }
            updatedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
                std::max(0.0, oldSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter + deltaFluidMass);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                updatedSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
                    std::max(0.0, oldSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +
                                      deltaSoluteMass[speciesIndex]);
            }

            if (parameters.enableFixedBasalFluidTable &&
                state.midpointElevationMeters <= parameters.fixedBasalFluidTableElevationMeters) {
                detail::applyFixedBasalFluidTableBoundary(updatedSpan, state, catalog, cellAreaSquareMeters, localFlux);
            }

            if (parameters.enablePoreFluidSolidification) {
                detail::applyPoreFluidThermalSolidification(updatedSpan, catalog, substepDeltaSeconds,
                                                            cellAreaSquareMeters, localTransfers, localFlux);
            }
            synchronizeSpanDerivedState(updatedSpan, catalog);
        }

        columnFluxes[columnIndex] = localFlux;
        columnTransfers[columnIndex] = localTransfers;
    });

    volume.spans = std::move(nextSpans);
    detail::reduceColumnBoundaryFluxes(columnFluxes, boundaryFluxesInOut);
    reducePhaseTransfers(columnTransfers, internalPhaseTransfersInOut);
}

} // namespace derivean::engine::stratifiedContinuum
