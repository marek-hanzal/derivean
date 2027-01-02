#pragma once

#include "fast-mathematics/fn/FastExponential.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/AdvanceReactiveMineralTransfer.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum::detail {

// Computes smooth, continuous per-species soluble solid mass fraction and reactive specific surface area across all 7
// constituent end-members without discrete dominant-mineral switches.
inline void evaluateSpanReactiveSpeciesMetrics(const StratifiedColumnSpan& span,
                                               const StratifiedContinuumMaterialCatalog& catalog,
                                               std::uint32_t speciesIndex, double& solubleMassFractionOut,
                                               double& reactiveSpecificSurfaceAreaPerMeterOut) noexcept {
    solubleMassFractionOut = 0.0;
    reactiveSpecificSurfaceAreaPerMeterOut = 0.0;
    const ResolvedConstituentVolumeMix mix =
        computeConstituentVolumeMix(span.constituentSolidMassFractions, span.materialPropertyRowIndex, catalog);
    const double areaScale = std::max(1.0, static_cast<double>(span.reactiveSurfaceAreaScale));
    for (std::uint32_t rowIndex = 0U; rowIndex < mix.activeRows; ++rowIndex) {
        if (!(mix.massFractions[rowIndex] > 0.0)) {
            continue;
        }
        const SolidMatrixPropertyRow& row = catalog.solidMaterialRows[rowIndex];
        if (row.primaryReactiveSpeciesRowIndex != speciesIndex) {
            continue;
        }
        solubleMassFractionOut += mix.massFractions[rowIndex] * std::clamp(row.solubleSolidMassFraction, 0.0, 1.0);
        reactiveSpecificSurfaceAreaPerMeterOut +=
            areaScale * mix.volumeFractions[rowIndex] * std::max(0.0, row.reactiveSpecificSurfaceAreaPerMeter);
    }
}

inline void applySpeciesKineticTransfer(StratifiedColumnSpan& span, const SolidMatrixPropertyRow& solidRow,
                                        const StratifiedContinuumMaterialCatalog& catalog, std::uint32_t speciesIndex,
                                        double thicknessMeters, double fluidVolumeDepthMeters,
                                        double porePressureMegapascals, double stepDeltaSeconds,
                                        double cellAreaSquareMeters,
                                        StratifiedInternalPhaseTransfers& localPhaseTransfersInOut) noexcept {
    const ReactiveSoluteSpeciesRow& speciesRow = resolveReactiveSoluteRow(catalog, speciesIndex);
    const double spanTemperature = static_cast<double>(span.temperatureKelvin);
    const double equilibriumConcentration = computeReactiveEquilibriumConcentrationKilogramsPerCubicMeter(
        speciesRow, spanTemperature, porePressureMegapascals, catalog.atmosphericPressureMegapascals);
    const double equilibriumSoluteMass = equilibriumConcentration * fluidVolumeDepthMeters;
    const double currentSoluteMass = span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
    const double kineticRate = computeReactiveKineticRateKilogramsPerSquareMeterPerSecond(speciesRow, spanTemperature);
    double speciesSolubleFraction = 0.0;
    double speciesReactiveAreaPerMeter = 0.0;
    evaluateSpanReactiveSpeciesMetrics(span, catalog, speciesIndex, speciesSolubleFraction,
                                       speciesReactiveAreaPerMeter);
    const double areaScale = std::max(1.0, static_cast<double>(span.reactiveSurfaceAreaScale));
    const double effectiveAreaPerMeter =
        (equilibriumSoluteMass > currentSoluteMass)
            ? speciesReactiveAreaPerMeter
            : (std::max(0.0, solidRow.reactiveSpecificSurfaceAreaPerMeter) * areaScale);
    const double wettedReactiveAreaPerHorizontalArea = effectiveAreaPerMeter * thicknessMeters *
                                                       static_cast<double>(span.poreFluid.saturationFraction) *
                                                       std::max(1.0 - static_cast<double>(span.porosityFraction), 0.10);
    const double relaxationRatePerSecond =
        equilibriumSoluteMass > 1.0e-18 ? ((wettedReactiveAreaPerHorizontalArea * kineticRate) / equilibriumSoluteMass)
                                        : 0.0;
    const double relaxationFactor = 1.0 - fastMathematics::evaluateFastExponential(-std::min(
                                              relaxationRatePerSecond * stepDeltaSeconds, maximumExponentMagnitude));
    const double idealTransferToSolute = (equilibriumSoluteMass - currentSoluteMass) * relaxationFactor;

    if (idealTransferToSolute > 0.0) {
        if (speciesSolubleFraction <= 0.0) {
            return;
        }
        const double dissolvedMass = std::min(
            {idealTransferToSolute,
             span.solidMassKilogramsPerSquareMeter * std::clamp(speciesSolubleFraction, 0.0, 1.0),
             std::max(0.0, speciesRow.maximumSoluteConcentrationKilogramsPerCubicMeter * fluidVolumeDepthMeters -
                               currentSoluteMass)});
        if (dissolvedMass > 0.0) {
            const double oldSolidMass = std::max(span.solidMassKilogramsPerSquareMeter, 1.0e-12);
            span.solidMassKilogramsPerSquareMeter -= dissolvedMass;
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] += dissolvedMass;
            const double dissolvedFraction = std::clamp(dissolvedMass / oldSolidMass, 0.0, 1.0);
            span.cementationFraction = static_cast<float>(
                std::clamp(static_cast<double>(span.cementationFraction) * (1.0 - dissolvedFraction), 0.0, 1.0));
            localPhaseTransfersInOut.dissolvedSolidToSoluteMassKilograms[speciesIndex] +=
                dissolvedMass * cellAreaSquareMeters;
        }
    } else if (idealTransferToSolute < 0.0) {
        const double precipitatedDensity = std::max(speciesRow.precipitatedSolidDensityKilogramsPerCubicMeter, 1.0);
        const double currentSolidVolume =
            span.solidMassKilogramsPerSquareMeter /
            std::max(static_cast<double>(span.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
        const double currentPorosity =
            std::clamp(1.0 - (currentSolidVolume / thicknessMeters), minimumPhysicalPorosityFraction, 1.0);
        const double precipitatedMass =
            std::min({-idealTransferToSolute, currentSoluteMass,
                      std::max(0.0, (currentPorosity - solidRow.minimumPorosityFraction) * thicknessMeters) *
                          precipitatedDensity});
        if (precipitatedMass > 0.0) {
            const double addedSolidVolume = precipitatedMass / precipitatedDensity;
            const double oldPoreVolume = std::max(currentPorosity * thicknessMeters, minimumFluidVolumeDepthMeters);
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] -= precipitatedMass;
            span.solidMassKilogramsPerSquareMeter += precipitatedMass;
            if (currentSolidVolume + addedSolidVolume > 1.0e-12) {
                span.effectiveSolidGrainDensityKilogramsPerCubicMeter =
                    static_cast<float>(span.solidMassKilogramsPerSquareMeter / (currentSolidVolume + addedSolidVolume));
            }
            const double poreFilledRatio = std::clamp(addedSolidVolume / oldPoreVolume, 0.0, 1.0);
            span.cementationFraction = static_cast<float>(std::clamp(
                static_cast<double>(span.cementationFraction) + poreFilledRatio * speciesRow.cementationEffectiveness,
                0.0, 1.0));
            localPhaseTransfersInOut.precipitatedSoluteToSolidMassKilograms[speciesIndex] +=
                precipitatedMass * cellAreaSquareMeters;
        }
    }
}

} // namespace derivean::engine::stratifiedContinuum::detail
