#include "stratified-continuum/fn/PreparePercolationHydraulics.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"

#include <algorithm>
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

    for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
        const std::size_t spanIndex = endOffset - 1U - reverseStep;
        const StratifiedColumnSpan& span = volume.spans[spanIndex];
        const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
        const CarrierFluidPropertyRow& fluidRow =
            resolveCarrierFluidRow(catalog, span.poreFluid.carrierFluidPropertyRowIndex);
        PreparedSpanHydraulics& state = hydraulics[spanIndex];

        state.thicknessMeters =
            std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
        state.midpointElevationMeters = 0.5 * (span.bottomElevationMeters + span.topElevationMeters);
        state.saturatedPermeabilitySquareMeters =
            computeTotalIntrinsicPermeabilitySquareMeters(solidRow, span.porosityFraction, span.brittleDamageFraction);
        state.effectiveSaturationFraction =
            computeEffectiveSaturationFraction(span.poreFluid.saturationFraction, solidRow.residualSaturationFraction);
        state.relativePermeability = computeMualemVanGenuchtenRelativePermeability(
            state.effectiveSaturationFraction, solidRow.vanGenuchtenPoreSizeExponent);
        state.fluidDensityKilogramsPerCubicMeter = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);

        double totalSoluteConcentration = 0.0;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            totalSoluteConcentration += span.poreFluid.soluteConcentrationKilogramsPerCubicMeter[speciesIndex];
        }
        state.dynamicViscosityPascalSeconds = computeCarrierFluidDynamicViscosityPascalSeconds(
            fluidRow, span.temperatureKelvin, totalSoluteConcentration);
        state.capillaryHeadMeters =
            computeVanGenuchtenCapillaryHeadMeters(state.effectiveSaturationFraction, solidRow, fluidRow);
        state.isSaturated = span.poreFluid.saturationFraction >= (1.0 - 1.0e-5);
        state.isTopSpanInColumn = (spanIndex + 1U == endOffset);

        const double maximumPoreFluidMass =
            span.porosityFraction * state.thicknessMeters * state.fluidDensityKilogramsPerCubicMeter;
        state.availableFluidMassKilogramsPerSquareMeter =
            std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
        state.remainingPoreCapacityMassKilogramsPerSquareMeter =
            std::max(0.0, maximumPoreFluidMass - state.availableFluidMassKilogramsPerSquareMeter);

        if (parameters.enableFixedBasalFluidTable &&
            state.midpointElevationMeters <= parameters.fixedBasalFluidTableElevationMeters) {
            state.totalHydraulicHeadMeters = parameters.fixedBasalFluidTableElevationMeters;
            state.isSaturated = true;
            state.relativePermeability = 1.0;
        } else if (state.isSaturated) {
            const bool touchesSaturatedAbove = (spanIndex + 1U < endOffset) && hydraulics[spanIndex + 1U].isSaturated &&
                                               (volume.spans[spanIndex + 1U].bottomElevationMeters <=
                                                span.topElevationMeters + verticalContactToleranceMeters);
            state.totalHydraulicHeadMeters = touchesSaturatedAbove ? hydraulics[spanIndex + 1U].totalHydraulicHeadMeters
                                                                   : state.midpointElevationMeters;
        } else {
            state.totalHydraulicHeadMeters = state.midpointElevationMeters + state.capillaryHeadMeters;
        }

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

void computeSpanRawBoundaryRates(std::size_t spanIndex, const StratifiedMatterVolume& volume,
                                 const PreparedSpanHydraulics& state, const StratifiedContinuumMaterialCatalog& catalog,
                                 const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                 double& rawRechargeMassOut, double& rawSeepageMassOut,
                                 double& rawEvaporationMassOut) noexcept {
    const StratifiedColumnSpan& span = volume.spans[spanIndex];
    const CarrierFluidPropertyRow& fluidRow =
        resolveCarrierFluidRow(catalog, span.poreFluid.carrierFluidPropertyRowIndex);
    rawRechargeMassOut = 0.0;
    rawSeepageMassOut = 0.0;
    rawEvaporationMassOut = 0.0;

    if (state.isTopSpanInColumn && parameters.topSurfaceRechargeFluxMetersPerSecond > 0.0) {
        const CarrierFluidPropertyRow& rechargeRow =
            resolveCarrierFluidRow(catalog, parameters.topSurfaceRechargeCarrierFluidRowIndex);
        rawRechargeMassOut = parameters.topSurfaceRechargeFluxMetersPerSecond * substepDeltaSeconds *
                             rechargeRow.fluidDensityKilogramsPerCubicMeter;
    }
    if (parameters.enableLateralSeepageOutflow && state.exposedLateralHeightRatio > 0.0 &&
        span.poreFluid.saturationFraction > 0.85 && state.totalHydraulicHeadMeters >= state.midpointElevationMeters) {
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
                                span.poreFluid.saturationFraction * state.fluidDensityKilogramsPerCubicMeter;
    }
}

double applyPoreFluidThermalSolidification(StratifiedColumnSpan& span,
                                           const StratifiedContinuumMaterialCatalog& catalog,
                                           double substepDeltaSeconds) noexcept {
    const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
    const CarrierFluidPropertyRow& fluidRow =
        resolveCarrierFluidRow(catalog, span.poreFluid.carrierFluidPropertyRowIndex);
    if (!fluidRow.canSolidifyIntoMatrix || fluidRow.solidificationRatePerSecond <= 0.0 ||
        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter <= 0.0 ||
        span.temperatureKelvin >= fluidRow.liquidusTemperatureKelvin) {
        return 0.0;
    }

    const double temperatureSpan =
        std::max(fluidRow.liquidusTemperatureKelvin - fluidRow.solidusTemperatureKelvin, 1.0);
    const double undercoolingFraction =
        span.temperatureKelvin <= fluidRow.solidusTemperatureKelvin
            ? 1.0
            : std::clamp((fluidRow.liquidusTemperatureKelvin - span.temperatureKelvin) / temperatureSpan, 0.0, 1.0);
    const double freezeFraction = 1.0 - std::exp(-fluidRow.solidificationRatePerSecond * undercoolingFraction *
                                                 std::max(substepDeltaSeconds, 0.0));
    const double candidateFluidFreezeMass = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter * freezeFraction;
    const double thicknessMeters =
        std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
    const double availableSolidVolumeRoom =
        std::max(0.0, (span.porosityFraction - solidRow.minimumPorosityFraction) * thicknessMeters);
    const double solidifiedDensity = std::max(fluidRow.solidifiedDensityKilogramsPerCubicMeter, 1.0);
    const double frozenFluidMass = std::min(candidateFluidFreezeMass, availableSolidVolumeRoom * solidifiedDensity);
    if (frozenFluidMass <= 0.0) {
        return 0.0;
    }

    const double trappedSoluteFraction =
        std::clamp(frozenFluidMass / span.poreFluid.carrierFluidMassKilogramsPerSquareMeter, 0.0, 1.0);
    double trappedSoluteMassSum = 0.0;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        const double trappedSolute =
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] * trappedSoluteFraction;
        span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -= trappedSolute;
        trappedSoluteMassSum += trappedSolute;
    }

    const double oldSolidVolume =
        span.solidMassKilogramsPerSquareMeter / std::max(span.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
    const double addedSolidMass = frozenFluidMass + trappedSoluteMassSum;
    const double addedSolidVolume = addedSolidMass / solidifiedDensity;
    const double oldPoreVolume = std::max(span.porosityFraction * thicknessMeters, minimumFluidVolumeDepthMeters);

    span.poreFluid.carrierFluidMassKilogramsPerSquareMeter -= frozenFluidMass;
    span.solidMassKilogramsPerSquareMeter += addedSolidMass;
    if (oldSolidVolume + addedSolidVolume > 1.0e-12) {
        span.effectiveSolidGrainDensityKilogramsPerCubicMeter =
            span.solidMassKilogramsPerSquareMeter / (oldSolidVolume + addedSolidVolume);
    }
    const double filledPoreFraction = std::clamp(addedSolidVolume / oldPoreVolume, 0.0, 1.0);
    span.cementationFraction = std::clamp(
        span.cementationFraction + filledPoreFraction * fluidRow.solidifiedCementationContribution, 0.0, 1.0);
    span.brittleDamageFraction = std::clamp(span.brittleDamageFraction * (1.0 - filledPoreFraction), 0.0, 1.0);
    return frozenFluidMass;
}

} // namespace derivean::engine::stratifiedContinuum::detail
