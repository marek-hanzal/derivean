#include "stratified-continuum/fn/AdvanceReactiveMineralTransfer.hpp"

#include "matter/fn/MaterialTotals.hpp"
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

void applySpeciesKineticTransfer(StratifiedColumnSpan& span, const SolidMatrixPropertyRow& solidRow,
                                 const StratifiedContinuumMaterialCatalog& catalog, std::uint32_t speciesIndex,
                                 double thicknessMeters, double fluidVolumeDepthMeters, double porePressureMegapascals,
                                 double stepDeltaSeconds, double cellAreaSquareMeters, double& localDissolvedMassInOut,
                                 double& localPrecipitatedMassInOut) noexcept {
    const ReactiveSoluteSpeciesRow& speciesRow = resolveReactiveSoluteRow(catalog, speciesIndex);
    const double equilibriumConcentration = computeReactiveEquilibriumConcentrationKilogramsPerCubicMeter(
        speciesRow, span.temperatureKelvin, porePressureMegapascals, catalog.atmosphericPressureMegapascals);
    const double equilibriumSoluteMass = equilibriumConcentration * fluidVolumeDepthMeters;
    const double currentSoluteMass = span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
    const double kineticRate =
        computeReactiveKineticRateKilogramsPerSquareMeterPerSecond(speciesRow, span.temperatureKelvin);
    const double wettedReactiveAreaPerHorizontalArea = std::max(0.0, solidRow.reactiveSpecificSurfaceAreaPerMeter) *
                                                       thicknessMeters * span.poreFluid.saturationFraction *
                                                       std::max(1.0 - span.porosityFraction, 0.10);
    const double relaxationRatePerSecond =
        equilibriumSoluteMass > 1.0e-18 ? ((wettedReactiveAreaPerHorizontalArea * kineticRate) / equilibriumSoluteMass)
                                        : 0.0;
    const double relaxationFactor =
        1.0 - std::exp(-std::min(relaxationRatePerSecond * stepDeltaSeconds, maximumExponentMagnitude));
    const double idealTransferToSolute = (equilibriumSoluteMass - currentSoluteMass) * relaxationFactor;

    if (idealTransferToSolute > 0.0) {
        if (speciesIndex != solidRow.primaryReactiveSpeciesRowIndex || solidRow.solubleSolidMassFraction <= 0.0) {
            return;
        }
        const double availableSolubleSolidMass =
            span.solidMassKilogramsPerSquareMeter * std::clamp(solidRow.solubleSolidMassFraction, 0.0, 1.0);
        const double maximumSoluteMassAllowed =
            std::max(0.0, speciesRow.maximumSoluteConcentrationKilogramsPerCubicMeter * fluidVolumeDepthMeters -
                              currentSoluteMass);
        const double dissolvedMass =
            std::min({idealTransferToSolute, availableSolubleSolidMass, maximumSoluteMassAllowed});
        if (dissolvedMass > 0.0) {
            const double oldSolidMass = std::max(span.solidMassKilogramsPerSquareMeter, 1.0e-12);
            span.solidMassKilogramsPerSquareMeter -= dissolvedMass;
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] += dissolvedMass;
            const double dissolvedFraction = std::clamp(dissolvedMass / oldSolidMass, 0.0, 1.0);
            span.cementationFraction = std::clamp(span.cementationFraction * (1.0 - dissolvedFraction), 0.0, 1.0);
            localDissolvedMassInOut += dissolvedMass * cellAreaSquareMeters;
        }
    } else if (idealTransferToSolute < 0.0) {
        const double desiredPrecipitationMass = -idealTransferToSolute;
        const double precipitatedDensity = std::max(speciesRow.precipitatedSolidDensityKilogramsPerCubicMeter, 1.0);
        const double currentSolidVolume = span.solidMassKilogramsPerSquareMeter /
                                          std::max(span.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
        const double currentPorosity =
            std::clamp(1.0 - (currentSolidVolume / thicknessMeters), minimumPhysicalPorosityFraction, 1.0);
        const double availablePoreVolumeForSolid =
            std::max(0.0, (currentPorosity - solidRow.minimumPorosityFraction) * thicknessMeters);
        const double precipitatedMass =
            std::min({desiredPrecipitationMass, currentSoluteMass, availablePoreVolumeForSolid * precipitatedDensity});
        if (precipitatedMass > 0.0) {
            const double addedSolidVolume = precipitatedMass / precipitatedDensity;
            const double oldPoreVolume = std::max(currentPorosity * thicknessMeters, minimumFluidVolumeDepthMeters);
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -= precipitatedMass;
            span.solidMassKilogramsPerSquareMeter += precipitatedMass;
            if (currentSolidVolume + addedSolidVolume > 1.0e-12) {
                span.effectiveSolidGrainDensityKilogramsPerCubicMeter =
                    span.solidMassKilogramsPerSquareMeter / (currentSolidVolume + addedSolidVolume);
            }
            const double poreFilledRatio = std::clamp(addedSolidVolume / oldPoreVolume, 0.0, 1.0);
            span.cementationFraction =
                std::clamp(span.cementationFraction + poreFilledRatio * speciesRow.cementationEffectiveness, 0.0, 1.0);
            localPrecipitatedMassInOut += precipitatedMass * cellAreaSquareMeters;
        }
    }
}

void advanceSingleColumnReactiveTransfer(std::size_t columnIndex, const StratifiedMatterVolume& volume,
                                         const StratifiedContinuumMaterialCatalog& catalog, double stepDeltaSeconds,
                                         std::vector<StratifiedColumnSpan>& updatedColumnSpansOut,
                                         StratifiedVolumeBoundaryFluxes& localBoundaryFluxOut,
                                         std::uint64_t& localOpenedVoidCountOut, double& localDissolvedMassOut,
                                         double& localPrecipitatedMassOut) {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const std::uint32_t speciesCount = std::min<std::uint32_t>(
        catalog.activeReactiveSoluteSpeciesCount, static_cast<std::uint32_t>(maximumReactiveSoluteSpeciesCount));

    updatedColumnSpansOut.clear();
    updatedColumnSpansOut.reserve(endOffset - beginOffset);
    double drainedSolidPerArea = 0.0;
    double drainedFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolutePerArea{};

    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        StratifiedColumnSpan span = volume.spans[spanIndex];
        const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
        const CarrierFluidPropertyRow& fluidRow =
            resolveCarrierFluidRow(catalog, span.poreFluid.carrierFluidPropertyRowIndex);
        const double thicknessMeters =
            std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
        const double fluidVolumeDepthMeters = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter /
                                              std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);

        if (fluidVolumeDepthMeters > minimumFluidVolumeDepthMeters && span.poreFluid.saturationFraction > 1.0e-6) {
            const double porePressureMegapascals =
                catalog.atmosphericPressureMegapascals + std::max(0.0, span.compressiveStressMegapascals) * 0.35;
            for (std::uint32_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                applySpeciesKineticTransfer(span, solidRow, catalog, speciesIndex, thicknessMeters,
                                            fluidVolumeDepthMeters, porePressureMegapascals, stepDeltaSeconds,
                                            cellAreaSquareMeters, localDissolvedMassOut, localPrecipitatedMassOut);
            }
        }

        synchronizeSpanDerivedState(span, catalog);
        detail::expelExcessFluidFromReducedPoreSpace(span, catalog, thicknessMeters, drainedFluidPerArea,
                                                     drainedSolutePerArea);
        synchronizeSpanDerivedState(span, catalog);

        // Open an explicit free air void when dissolution drops solid fraction below skeleton percolation threshold.
        if (span.porosityFraction > solidRow.percolationCollapsePorosityThreshold ||
            span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
            ++localOpenedVoidCountOut;
            if (span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
                drainedSolidPerArea += std::max(0.0, span.solidMassKilogramsPerSquareMeter);
                drainedFluidPerArea += std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    drainedSolutePerArea[speciesIndex] +=
                        std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
                }
                continue;
            }
            const double remainingSolidVolume = span.solidMassKilogramsPerSquareMeter /
                                                std::max(span.effectiveSolidGrainDensityKilogramsPerCubicMeter, 1.0);
            const double settledThicknessMeters =
                std::max(remainingSolidVolume / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);
            if (settledThicknessMeters < thicknessMeters - verticalContactToleranceMeters) {
                span.topElevationMeters = span.bottomElevationMeters + settledThicknessMeters;
                span.cementationFraction = 0.0;
                span.brittleDamageFraction = 1.0;
                synchronizeSpanDerivedState(span, catalog);
                detail::expelExcessFluidFromReducedPoreSpace(span, catalog, settledThicknessMeters, drainedFluidPerArea,
                                                             drainedSolutePerArea);
                synchronizeSpanDerivedState(span, catalog);
            }
        }
        updatedColumnSpansOut.push_back(span);
    }

    canonicalizeColumnSpans(updatedColumnSpansOut, catalog, drainedSolidPerArea, drainedFluidPerArea,
                            drainedSolutePerArea);
    localBoundaryFluxOut.weatheredExportSolidMassKilograms = drainedSolidPerArea * cellAreaSquareMeters;
    localBoundaryFluxOut.seepageOutflowCarrierFluidMassKilograms = drainedFluidPerArea * cellAreaSquareMeters;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        localBoundaryFluxOut.seepageOutflowSoluteMassKilograms[speciesIndex] =
            drainedSolutePerArea[speciesIndex] * cellAreaSquareMeters;
    }
}

} // namespace

double computeReactiveEquilibriumConcentrationKilogramsPerCubicMeter(const ReactiveSoluteSpeciesRow& speciesRow,
                                                                     double temperatureKelvin,
                                                                     double porePressureMegapascals,
                                                                     double atmosphericPressureMegapascals) noexcept {
    const double deltaTemperature = temperatureKelvin - speciesRow.referenceTemperatureKelvin;
    const double deltaPressure = porePressureMegapascals - atmosphericPressureMegapascals;
    const double exponent = std::clamp(speciesRow.solubilityTemperatureSlopePerKelvin * deltaTemperature +
                                           speciesRow.solubilityPressureFactorPerMegapascal * deltaPressure,
                                       -maximumExponentMagnitude, maximumExponentMagnitude);
    const double rawConcentration =
        speciesRow.referenceEquilibriumConcentrationKilogramsPerCubicMeter * std::exp(exponent);
    return std::clamp(rawConcentration, 1.0e-6,
                      std::max(speciesRow.maximumSoluteConcentrationKilogramsPerCubicMeter, 1.0e-6));
}

double computeReactiveKineticRateKilogramsPerSquareMeterPerSecond(const ReactiveSoluteSpeciesRow& speciesRow,
                                                                  double temperatureKelvin) noexcept {
    const double boundedTemperature = std::max(temperatureKelvin, minimumTemperatureKelvin);
    const double referenceTemperature = std::max(speciesRow.referenceTemperatureKelvin, minimumTemperatureKelvin);
    const double exponent = std::clamp(-speciesRow.activationTemperatureKelvin *
                                           ((1.0 / boundedTemperature) - (1.0 / referenceTemperature)),
                                       -maximumExponentMagnitude, maximumExponentMagnitude);
    return std::max(0.0, speciesRow.referenceKineticRateKilogramsPerSquareMeterPerSecond * std::exp(exponent));
}

void advanceReactiveMineralTransfer(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                    const StratifiedEvolutionParameters& parameters, double stepDeltaSeconds,
                                    StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                    std::uint64_t& openedVoidSpanCountInOut,
                                    double& netDissolvedSolidMassKilogramsInOut,
                                    double& netPrecipitatedSolidMassKilogramsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (columnCount == 0U || volume.spans.empty() || stepDeltaSeconds <= 0.0) {
        return;
    }

    std::vector<std::vector<StratifiedColumnSpan>> perColumnSpans(columnCount);
    std::vector<StratifiedVolumeBoundaryFluxes> columnFluxes(columnCount);
    std::vector<std::uint64_t> columnOpenedVoidCounts(columnCount, 0U);
    std::vector<double> columnDissolvedMasses(columnCount, 0.0);
    std::vector<double> columnPrecipitatedMasses(columnCount, 0.0);

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        advanceSingleColumnReactiveTransfer(columnIndex, volume, catalog, stepDeltaSeconds, perColumnSpans[columnIndex],
                                            columnFluxes[columnIndex], columnOpenedVoidCounts[columnIndex],
                                            columnDissolvedMasses[columnIndex], columnPrecipitatedMasses[columnIndex]);
    });

    detail::packCanonicalColumnSpansIntoVolume(perColumnSpans, volume);
    detail::reduceColumnBoundaryFluxes(columnFluxes, boundaryFluxesInOut);

    world::CompensatedSum dissolvedSum{};
    world::CompensatedSum precipitatedSum{};
    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        openedVoidSpanCountInOut += columnOpenedVoidCounts[columnIndex];
        world::accumulate(dissolvedSum, columnDissolvedMasses[columnIndex]);
        world::accumulate(precipitatedSum, columnPrecipitatedMasses[columnIndex]);
    }
    netDissolvedSolidMassKilogramsInOut += world::combined(dissolvedSum);
    netPrecipitatedSolidMassKilogramsInOut += world::combined(precipitatedSum);
}

} // namespace derivean::engine::stratifiedContinuum
