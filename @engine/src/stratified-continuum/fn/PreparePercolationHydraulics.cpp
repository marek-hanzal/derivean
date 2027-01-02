#include "stratified-continuum/fn/PreparePercolationHydraulics.hpp"

#include "fast-mathematics/fn/FastExponential.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum::detail {

void prepareColumnPercolationHydraulics(std::size_t columnIndex, const StratifiedMatterVolume& volume,
                                        const StratifiedContinuumMaterialCatalog& catalog,
                                        const StratifiedEvolutionParameters& parameters,
                                        std::vector<PreparedSpanHydraulics>& hydraulics) noexcept {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    if (beginOffset >= endOffset) {
        return;
    }

    const bool allowDryFastPath =
        !(parameters.topSurfaceRechargeFluxMetersPerSecond > 0.0) && !parameters.enableFixedBasalFluidTable;
    for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
        const std::size_t spanIndex = endOffset - 1U - reverseStep;
        const StratifiedColumnSpan& span = volume.spans[spanIndex];
        PreparedSpanHydraulics& state = hydraulics[spanIndex];
        state.carrierFluidPropertyRowIndex = span.carrierFluidPropertyRowIndex;
        state.thicknessMeters =
            std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
        state.midpointElevationMeters = 0.5 * (span.bottomElevationMeters + span.topElevationMeters);
        state.isTopSpanInColumn = (spanIndex + 1U == endOffset);
        state.availableFluidMassKilogramsPerSquareMeter =
            std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
        if (allowDryFastPath && state.availableFluidMassKilogramsPerSquareMeter <= 0.0 &&
            hasNoAdjacentFluidInNeighborhood(columnIndex, beginOffset, endOffset, spanIndex, volume)) {
            state.isEffectivelyDry = true;
            state.isIsolatedDry = true;
            continue;
        }
        SolidMatrixPropertyRow blendedSolidScratch{};
        const SolidMatrixPropertyRow& solidRow = resolveEffectiveSolidMatrixRow(span, catalog, blendedSolidScratch);
        const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
        state.saturatedPermeabilitySquareMeters = computeSpanTotalIntrinsicPermeabilitySquareMeters(span, solidRow);
        const double spanSaturation = static_cast<double>(span.poreFluid.saturationFraction);
        state.effectiveSaturationFraction =
            computeEffectiveSaturationFraction(spanSaturation, solidRow.residualSaturationFraction);
        state.relativePermeability = computeMualemVanGenuchtenRelativePermeability(
            state.effectiveSaturationFraction, solidRow.vanGenuchtenPoreSizeExponent);
        state.fluidDensityKilogramsPerCubicMeter = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
        double totalSoluteConcentration = 0.0;
        for (const float concentration : span.poreFluid.soluteConcentrationKilogramsPerCubicMeter) {
            totalSoluteConcentration += static_cast<double>(concentration);
        }
        state.dynamicViscosityPascalSeconds = computeCarrierFluidDynamicViscosityPascalSeconds(
            fluidRow, static_cast<double>(span.temperatureKelvin), totalSoluteConcentration);
        state.capillaryHeadMeters =
            computeVanGenuchtenCapillaryHeadMeters(state.effectiveSaturationFraction, solidRow, fluidRow);
        state.isSaturated = spanSaturation >= (1.0 - 1.0e-5);
        const double totalPoreVolumeDepthMeters = static_cast<double>(span.porosityFraction) * state.thicknessMeters;
        const double currentFluidVolumeDepthMeters =
            state.availableFluidMassKilogramsPerSquareMeter / state.fluidDensityKilogramsPerCubicMeter;
        state.isEffectivelyDry = (currentFluidVolumeDepthMeters <= minimumFluidVolumeDepthMeters);
        state.remainingPoreVolumeDepthMeters =
            std::max(0.0, totalPoreVolumeDepthMeters - currentFluidVolumeDepthMeters);

        if (parameters.enableFixedBasalFluidTable &&
            state.midpointElevationMeters <= parameters.fixedBasalFluidTableElevationMeters) {
            state.totalHydraulicHeadMeters = parameters.fixedBasalFluidTableElevationMeters;
            state.isSaturated = true;
            state.relativePermeability = 1.0;
        } else if (state.isSaturated) {
            const bool touchesSaturatedAbove =
                (spanIndex + 1U < endOffset) && hydraulics[spanIndex + 1U].isSaturated &&
                hydraulics[spanIndex + 1U].carrierFluidPropertyRowIndex == state.carrierFluidPropertyRowIndex &&
                (volume.spans[spanIndex + 1U].bottomElevationMeters <=
                 span.topElevationMeters + verticalContactToleranceMeters);
            state.totalHydraulicHeadMeters = touchesSaturatedAbove ? hydraulics[spanIndex + 1U].totalHydraulicHeadMeters
                                                                   : state.midpointElevationMeters;
        } else {
            state.totalHydraulicHeadMeters = state.midpointElevationMeters + state.capillaryHeadMeters;
        }

        if (!state.isEffectivelyDry &&
            (parameters.enableLateralSeepageOutflow || parameters.enableExposedFaceEvaporation)) {
            double exposedLateralHeightSum = 0.0;
            forEachValidCardinalNeighborColumn(
                columnIndex, volume,
                [&](std::int64_t deltaEast, std::int64_t deltaNorth, std::size_t /*neighborColumnIndex*/) {
                    double coveredHeightMeters = 0.0;
                    forEachOverlappingNeighborSpan(columnIndex, span, volume, deltaEast, deltaNorth,
                                                   [&](std::size_t /*neighborSpanIndex*/, double overlapHeightMeters) {
                                                       coveredHeightMeters += overlapHeightMeters;
                                                   });
                    exposedLateralHeightSum += std::max(0.0, state.thicknessMeters - coveredHeightMeters);
                });
            state.exposedLateralHeightRatio = exposedLateralHeightSum / std::max(volume.columnSpacingMeters, 1.0e-3);
        }
    }
}

void computeSpanRawBoundaryRates(std::size_t spanIndex, const StratifiedMatterVolume& volume,
                                 const PreparedSpanHydraulics& state, const StratifiedContinuumMaterialCatalog& catalog,
                                 const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                 double& rawRechargeVolumeDepthOut, double& rawRechargeMassOut,
                                 double& rawSeepageMassOut, double& rawEvaporationMassOut) noexcept {
    const StratifiedColumnSpan& span = volume.spans[spanIndex];
    const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
    const double spanSaturation = static_cast<double>(span.poreFluid.saturationFraction);
    rawRechargeVolumeDepthOut = 0.0;
    rawRechargeMassOut = 0.0;
    rawSeepageMassOut = 0.0;
    rawEvaporationMassOut = 0.0;

    if (state.isTopSpanInColumn && parameters.topSurfaceRechargeFluxMetersPerSecond > 0.0) {
        const bool compatibleRechargeFluid =
            state.isEffectivelyDry ||
            (state.carrierFluidPropertyRowIndex == parameters.topSurfaceRechargeCarrierFluidRowIndex);
        if (compatibleRechargeFluid) {
            const CarrierFluidPropertyRow& rechargeRow =
                resolveCarrierFluidRow(catalog, parameters.topSurfaceRechargeCarrierFluidRowIndex);
            rawRechargeVolumeDepthOut = parameters.topSurfaceRechargeFluxMetersPerSecond * substepDeltaSeconds;
            rawRechargeMassOut =
                rawRechargeVolumeDepthOut * std::max(rechargeRow.fluidDensityKilogramsPerCubicMeter, 1.0);
        }
    }
    if (parameters.enableLateralSeepageOutflow && state.exposedLateralHeightRatio > 0.0 && spanSaturation > 0.85 &&
        state.totalHydraulicHeadMeters >= state.midpointElevationMeters) {
        const double seepageConductivity =
            (state.saturatedPermeabilitySquareMeters * state.relativePermeability *
             state.fluidDensityKilogramsPerCubicMeter * catalog.surfaceGravityMetersPerSecondSquared) /
            std::max(state.dynamicViscosityPascalSeconds, minimumDynamicViscosityPascalSeconds);
        const double positiveHeadExcess =
            std::max(state.totalHydraulicHeadMeters - state.midpointElevationMeters, 0.5 * state.thicknessMeters);
        const double seepageGradient = positiveHeadExcess / std::max(volume.columnSpacingMeters, 1.0e-3);
        rawSeepageMassOut = seepageConductivity * seepageGradient * substepDeltaSeconds *
                            state.exposedLateralHeightRatio * state.fluidDensityKilogramsPerCubicMeter;
    }
    if (parameters.enableExposedFaceEvaporation && fluidRow.evaporationRateMetersPerSecond > 0.0 &&
        (state.isTopSpanInColumn || state.exposedLateralHeightRatio > 0.0)) {
        const double exposedAreaRatio = (state.isTopSpanInColumn ? 1.0 : 0.0) + state.exposedLateralHeightRatio;
        rawEvaporationMassOut = fluidRow.evaporationRateMetersPerSecond * substepDeltaSeconds * exposedAreaRatio *
                                spanSaturation * state.fluidDensityKilogramsPerCubicMeter;
    }
}

void applyPoreFluidThermalSolidification(StratifiedColumnSpan& span, const StratifiedContinuumMaterialCatalog& catalog,
                                         double substepDeltaSeconds, double cellAreaSquareMeters,
                                         StratifiedInternalPhaseTransfers& localPhaseTransfersInOut,
                                         StratifiedVolumeBoundaryFluxes& localBoundaryFluxesInOut) noexcept {
    const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
    const double spanTemperature = static_cast<double>(span.temperatureKelvin);
    const double currentFluidMass = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
    if (!fluidRow.canSolidifyIntoMatrix || fluidRow.solidificationRatePerSecond <= 0.0 || currentFluidMass <= 0.0 ||
        spanTemperature >= fluidRow.liquidusTemperatureKelvin) {
        return;
    }
    const double minimumSolidPorosity = evaluateEffectiveSolidMatrixRow(span, catalog).minimumPorosityFraction;
    const double temperatureSpan =
        std::max(fluidRow.liquidusTemperatureKelvin - fluidRow.solidusTemperatureKelvin, 1.0);
    const double undercoolingFraction =
        spanTemperature <= fluidRow.solidusTemperatureKelvin
            ? 1.0
            : std::clamp((fluidRow.liquidusTemperatureKelvin - spanTemperature) / temperatureSpan, 0.0, 1.0);
    const double freezeFraction =
        1.0 - fastMathematics::evaluateFastExponential(-fluidRow.solidificationRatePerSecond * undercoolingFraction *
                                                       std::max(substepDeltaSeconds, 0.0));
    const double thicknessMeters =
        std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
    const double spanPorosity = static_cast<double>(span.porosityFraction);
    const double availableSolidVolumeRoom = std::max(0.0, (spanPorosity - minimumSolidPorosity) * thicknessMeters);
    const double solidifiedDensity = std::max(fluidRow.solidifiedDensityKilogramsPerCubicMeter, 1.0);
    double totalSoluteMass = 0.0;
    for (const double soluteMass : span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter) {
        totalSoluteMass += std::max(0.0, soluteMass);
    }
    const double soluteToFluidMassRatio = currentFluidMass > 0.0 ? (totalSoluteMass / currentFluidMass) : 0.0;
    const double frozenFluidMass =
        std::min(currentFluidMass * freezeFraction,
                 (availableSolidVolumeRoom * solidifiedDensity) / (1.0 + soluteToFluidMassRatio));
    if (frozenFluidMass <= 0.0) {
        return;
    }
    const double trappedSoluteFraction = std::clamp(frozenFluidMass / currentFluidMass, 0.0, 1.0);
    double trappedSoluteMassSum = 0.0;
    for (std::size_t index = 0U; index < maximumReactiveSoluteSpeciesCount; ++index) {
        const double trapped = span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[index] * trappedSoluteFraction;
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[index] -= trapped;
        trappedSoluteMassSum += trapped;
        localPhaseTransfersInOut.solidifiedSoluteMassKilograms[index] += trapped * cellAreaSquareMeters;
    }
    const double oldSolidVolume =
        span.solidMassKilogramsPerSquareMeter /
        std::max(static_cast<double>(span.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
    const double addedSolidMass = frozenFluidMass + trappedSoluteMassSum;
    const double addedSolidVolume = addedSolidMass / solidifiedDensity;
    span.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= frozenFluidMass;
    span.solidMassKilogramsPerSquareMeter += addedSolidMass;
    if (oldSolidVolume + addedSolidVolume > 1.0e-12) {
        span.effectiveSolidGrainDensityKilogramsPerCubicMeter =
            static_cast<float>(span.solidMassKilogramsPerSquareMeter / (oldSolidVolume + addedSolidVolume));
    }
    const double filledPoreFraction = std::clamp(
        addedSolidVolume / std::max(spanPorosity * thicknessMeters, minimumFluidVolumeDepthMeters), 0.0, 1.0);
    span.cementationFraction = static_cast<float>(std::clamp(
        static_cast<double>(span.cementationFraction) + filledPoreFraction * fluidRow.solidifiedCementationContribution,
        0.0, 1.0));
    span.brittleDamageFraction = static_cast<float>(
        std::clamp(static_cast<double>(span.brittleDamageFraction) * (1.0 - filledPoreFraction), 0.0, 1.0));
    localPhaseTransfersInOut.solidifiedCarrierFluidMassKilograms += frozenFluidMass * cellAreaSquareMeters;
    double expelledFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> expelledSolutePerArea{};
    synchronizeSpanDerivedState(span, catalog);
    expelExcessFluidFromReducedPoreSpace(span, catalog, thicknessMeters, expelledFluidPerArea, expelledSolutePerArea);
    localBoundaryFluxesInOut.seepageOutflowCarrierFluidMassKilograms += expelledFluidPerArea * cellAreaSquareMeters;
    for (std::size_t index = 0U; index < maximumReactiveSoluteSpeciesCount; ++index) {
        localBoundaryFluxesInOut.seepageOutflowSoluteMassKilograms[index] +=
            expelledSolutePerArea[index] * cellAreaSquareMeters;
    }
}

void applyFixedBasalFluidTableBoundary(StratifiedColumnSpan& span, const PreparedSpanHydraulics& state,
                                       const StratifiedContinuumMaterialCatalog& catalog, double cellAreaSquareMeters,
                                       StratifiedVolumeBoundaryFluxes& localBoundaryFluxesInOut) noexcept {
    const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
    const double targetMass = static_cast<double>(span.porosityFraction) * state.thicknessMeters *
                              std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double priorMass = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
    const double replenishmentMass = targetMass - priorMass;
    span.poreFluid.carrierFluidMassKilogramsPerSquareMeter = targetMass;
    if (replenishmentMass >= 0.0) {
        localBoundaryFluxesInOut.rechargeInflowCarrierFluidMassKilograms += replenishmentMass * cellAreaSquareMeters;
        return;
    }
    const double drainedMass = -replenishmentMass;
    const double drainFraction = priorMass > 0.0 ? std::clamp(drainedMass / priorMass, 0.0, 1.0) : 0.0;
    localBoundaryFluxesInOut.seepageOutflowCarrierFluidMassKilograms += drainedMass * cellAreaSquareMeters;
    for (std::size_t index = 0U; index < maximumReactiveSoluteSpeciesCount; ++index) {
        const double drained = span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[index] * drainFraction;
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[index] -= drained;
        localBoundaryFluxesInOut.seepageOutflowSoluteMassKilograms[index] += drained * cellAreaSquareMeters;
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
