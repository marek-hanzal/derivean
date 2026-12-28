#include "stratified-continuum/fn/AdvanceUnsaturatedPercolation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/InternalPercolationFluxHelpers.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/PreparePercolationHydraulics.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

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
                                          double& solidifiedCarrierFluidMassKilogramsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t spanCount = volume.spans.size();
    if (columnCount == 0U || spanCount == 0U || substepDeltaSeconds <= 0.0) {
        return;
    }

    std::vector<detail::PreparedSpanHydraulics> hydraulics(spanCount);
    std::vector<double> donorScaleFactors(spanCount, 1.0);
    std::vector<double> receiverScaleFactors(spanCount, 1.0);
    std::vector<StratifiedColumnSpan> nextSpans = volume.spans;
    std::vector<StratifiedVolumeBoundaryFluxes> columnFluxes(columnCount);
    std::vector<double> columnSolidifiedMass(columnCount, 0.0);

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        detail::prepareColumnPercolationHydraulics(columnIndex, volume, catalog, parameters, hydraulics);
    });

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            double rawOutflowMass = 0.0;
            double rawInflowMass = 0.0;
            double rawRecharge = 0.0;
            double rawSeepage = 0.0;
            double rawEvaporation = 0.0;
            detail::computeSpanRawBoundaryRates(spanIndex, volume, hydraulics[spanIndex], catalog, parameters,
                                                substepDeltaSeconds, rawRecharge, rawSeepage, rawEvaporation);
            rawInflowMass += rawRecharge;
            rawOutflowMass += rawSeepage + rawEvaporation;

            detail::visitCanonicalSpanContacts(
                columnIndex, spanIndex, volume,
                [&](std::size_t neighborSpanIndex, double centerDistanceMeters, double areaRatio, bool isVertical) {
                    const detail::SymmetricContactTransfer contact = detail::evaluateSymmetricSpanContactTransfer(
                        spanIndex, neighborSpanIndex, centerDistanceMeters, areaRatio, isVertical, substepDeltaSeconds,
                        volume.spans, hydraulics, catalog);
                    if (contact.rawFluidMassTransferKilogramsPerSquareMeter <= 0.0) {
                        return;
                    }
                    if (contact.donorSpanIndex == spanIndex) {
                        rawOutflowMass += contact.rawFluidMassTransferKilogramsPerSquareMeter;
                    } else if (contact.receiverSpanIndex == spanIndex) {
                        rawInflowMass += contact.rawFluidMassTransferKilogramsPerSquareMeter;
                    }
                });

            const double availableOut = hydraulics[spanIndex].availableFluidMassKilogramsPerSquareMeter;
            const double availableIn = hydraulics[spanIndex].remainingPoreCapacityMassKilogramsPerSquareMeter;
            donorScaleFactors[spanIndex] =
                rawOutflowMass > availableOut && rawOutflowMass > 0.0 ? (availableOut / rawOutflowMass) : 1.0;
            receiverScaleFactors[spanIndex] =
                rawInflowMass > availableIn && rawInflowMass > 0.0 ? (availableIn / rawInflowMass) : 1.0;
        }
    });

    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        StratifiedVolumeBoundaryFluxes localFlux{};
        double localSolidifiedMass = 0.0;

        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            const StratifiedColumnSpan& oldSpan = volume.spans[spanIndex];
            StratifiedColumnSpan& updatedSpan = nextSpans[spanIndex];
            const detail::PreparedSpanHydraulics& state = hydraulics[spanIndex];
            double deltaFluidMass = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> deltaSoluteMass{};

            double rawRecharge = 0.0;
            double rawSeepage = 0.0;
            double rawEvaporation = 0.0;
            detail::computeSpanRawBoundaryRates(spanIndex, volume, state, catalog, parameters, substepDeltaSeconds,
                                                rawRecharge, rawSeepage, rawEvaporation);

            const double acceptedRecharge = rawRecharge * receiverScaleFactors[spanIndex];
            const double acceptedSeepage = rawSeepage * donorScaleFactors[spanIndex];
            const double acceptedEvaporation = rawEvaporation * donorScaleFactors[spanIndex];

            if (acceptedRecharge > 0.0) {
                const CarrierFluidPropertyRow& rechargeRow =
                    resolveCarrierFluidRow(catalog, parameters.topSurfaceRechargeCarrierFluidRowIndex);
                const double rechargeVolumeDepth =
                    acceptedRecharge / std::max(rechargeRow.fluidDensityKilogramsPerCubicMeter, 1.0);
                deltaFluidMass += acceptedRecharge;
                localFlux.rechargeInflowCarrierFluidMassKilograms += acceptedRecharge * cellAreaSquareMeters;
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    const double soluteAdded =
                        std::max(
                            0.0,
                            parameters.topSurfaceRechargeSoluteConcentrationsKilogramsPerCubicMeter[speciesIndex]) *
                        rechargeVolumeDepth;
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
                    if (contact.rawFluidMassTransferKilogramsPerSquareMeter <= 0.0) {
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

            updatedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter =
                std::max(0.0, oldSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter + deltaFluidMass);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                updatedSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] =
                    std::max(0.0, oldSpan.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] +
                                      deltaSoluteMass[speciesIndex]);
            }

            if (parameters.enableFixedBasalFluidTable &&
                state.midpointElevationMeters <= parameters.fixedBasalFluidTableElevationMeters) {
                const double targetSaturatedFluidMass =
                    updatedSpan.porosityFraction * state.thicknessMeters * state.fluidDensityKilogramsPerCubicMeter;
                const double replenishmentMass =
                    targetSaturatedFluidMass - updatedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
                updatedSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter = targetSaturatedFluidMass;
                if (replenishmentMass >= 0.0) {
                    localFlux.rechargeInflowCarrierFluidMassKilograms += replenishmentMass * cellAreaSquareMeters;
                } else {
                    localFlux.seepageOutflowCarrierFluidMassKilograms += (-replenishmentMass) * cellAreaSquareMeters;
                }
            }

            if (parameters.enablePoreFluidSolidification) {
                localSolidifiedMass +=
                    detail::applyPoreFluidThermalSolidification(updatedSpan, catalog, substepDeltaSeconds) *
                    cellAreaSquareMeters;
            }
            synchronizeSpanDerivedState(updatedSpan, catalog);
        }

        columnFluxes[columnIndex] = localFlux;
        columnSolidifiedMass[columnIndex] = localSolidifiedMass;
    });

    volume.spans = std::move(nextSpans);
    detail::reduceColumnBoundaryFluxes(columnFluxes, boundaryFluxesInOut);
    world::CompensatedSum solidifiedSum{};
    for (const double columnMass : columnSolidifiedMass) {
        world::accumulate(solidifiedSum, columnMass);
    }
    solidifiedCarrierFluidMassKilogramsInOut += world::combined(solidifiedSum);
}

} // namespace derivean::engine::stratifiedContinuum
