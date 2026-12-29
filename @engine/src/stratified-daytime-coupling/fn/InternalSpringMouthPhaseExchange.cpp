#include "stratified-daytime-coupling/fn/InternalPorousSurfaceExchangeHelpers.hpp"

#include "stratified-continuum/fn/AdvanceReactiveMineralTransfer.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

using namespace derivean::engine::stratifiedContinuum;

void applySpringMouthMineralAndMeltPhaseExchange(
    StratifiedColumnSpan& outcropSpan, double& dischargedFluidMassPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& dischargedSoluteMassPerAreaInOut,
    const StratifiedContinuumMaterialCatalog& catalog, const PorousSurfaceCouplingParameters& parameters,
    double stepDeltaSeconds, double cellAreaSquareMeters, CoupledDaytimePhaseTransfers& localPhaseTransfersInOut,
    double& precipitatedSolidMassKilogramsOut, double& solidifiedFluidMassKilogramsOut) noexcept {
    precipitatedSolidMassKilogramsOut = 0.0;
    solidifiedFluidMassKilogramsOut = 0.0;
    if (!(dischargedFluidMassPerAreaInOut > 0.0) || !(stepDeltaSeconds > 0.0)) {
        return;
    }
    const auto solidRow = evaluateEffectiveSolidMatrixRow(outcropSpan, catalog);
    const std::uint32_t fluidRowIndex = clampCarrierFluidRowIndex(outcropSpan.carrierFluidPropertyRowIndex);
    const auto& fluidRow = resolveCarrierFluidRow(catalog, fluidRowIndex);
    const double thicknessMeters =
        std::max(outcropSpan.topElevationMeters - outcropSpan.bottomElevationMeters, minimumSpanThicknessMeters);
    const double fluidDensity = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double ambientTemperature = std::max(parameters.ambientAirTemperatureKelvin, minimumTemperatureKelvin);

    auto computeAvailableSolidRoomMeters = [&]() noexcept {
        const double currentSolidVolume =
            outcropSpan.solidMassKilogramsPerSquareMeter /
            std::max(static_cast<double>(outcropSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
        const double currentFluidVolume = outcropSpan.poreFluid.carrierFluidMassKilogramsPerSquareMeter / fluidDensity;
        const double minimumOpenPore = std::max(solidRow.minimumPorosityFraction * thicknessMeters, currentFluidVolume);
        return std::max(0.0, thicknessMeters - currentSolidVolume - minimumOpenPore);
    };

    if (parameters.enableSpringMouthMineralPrecipitation) {
        const double dischargedFluidVolumeDepth = dischargedFluidMassPerAreaInOut / fluidDensity;
        const std::uint32_t speciesCount = std::min<std::uint32_t>(
            catalog.activeReactiveSoluteSpeciesCount, static_cast<std::uint32_t>(maximumReactiveSoluteSpeciesCount));
        for (std::uint32_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
            const double dischargedSolute = dischargedSoluteMassPerAreaInOut[speciesIndex];
            if (!(dischargedSolute > 0.0) || !(dischargedFluidVolumeDepth > 0.0)) {
                continue;
            }
            const auto& speciesRow = resolveReactiveSoluteRow(catalog, speciesIndex);
            const double atmosphericEquilibriumConcentration =
                computeReactiveEquilibriumConcentrationKilogramsPerCubicMeter(speciesRow, ambientTemperature,
                                                                              catalog.atmosphericPressureMegapascals,
                                                                              catalog.atmosphericPressureMegapascals);
            const double equilibriumSoluteMass = atmosphericEquilibriumConcentration * dischargedFluidVolumeDepth;
            if (dischargedSolute <= equilibriumSoluteMass) {
                continue;
            }
            const double kineticRate =
                computeReactiveKineticRateKilogramsPerSquareMeterPerSecond(speciesRow, ambientTemperature);
            const double reactiveArea = std::max(0.0, solidRow.reactiveSpecificSurfaceAreaPerMeter) *
                                        std::max(1.0, static_cast<double>(outcropSpan.reactiveSurfaceAreaScale)) *
                                        thicknessMeters * std::max(parameters.springMouthExposureExchangeScale, 0.0);
            const double relaxationRate =
                equilibriumSoluteMass > 1.0e-18 ? ((reactiveArea * kineticRate) / equilibriumSoluteMass) : 0.0;
            const double relaxationFactor =
                1.0 - std::exp(-std::min(relaxationRate * stepDeltaSeconds, maximumExponentMagnitude));
            const double precipitatedDensity = std::max(speciesRow.precipitatedSolidDensityKilogramsPerCubicMeter, 1.0);
            const double maximumPrecipitableMass = computeAvailableSolidRoomMeters() * precipitatedDensity;
            const double precipitatedMass = std::min({(dischargedSolute - equilibriumSoluteMass) * relaxationFactor,
                                                      dischargedSolute, maximumPrecipitableMass});
            if (!(precipitatedMass > 0.0)) {
                continue;
            }
            const double oldSolidVolume =
                outcropSpan.solidMassKilogramsPerSquareMeter /
                std::max(static_cast<double>(outcropSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
            const double addedSolidVolume = precipitatedMass / precipitatedDensity;
            dischargedSoluteMassPerAreaInOut[speciesIndex] -= precipitatedMass;
            outcropSpan.solidMassKilogramsPerSquareMeter += precipitatedMass;
            if (oldSolidVolume + addedSolidVolume > 1.0e-12) {
                outcropSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter = static_cast<float>(
                    outcropSpan.solidMassKilogramsPerSquareMeter / (oldSolidVolume + addedSolidVolume));
            }
            const double poreRoomScale = std::max(static_cast<double>(outcropSpan.porosityFraction) * thicknessMeters,
                                                  minimumFluidVolumeDepthMeters);
            outcropSpan.cementationFraction = static_cast<float>(std::clamp(
                static_cast<double>(outcropSpan.cementationFraction) +
                    std::clamp(addedSolidVolume / poreRoomScale, 0.0, 1.0) * speciesRow.cementationEffectiveness,
                0.0, 1.0));
            localPhaseTransfersInOut.baseTransfers.precipitatedSoluteToSolidMassKilograms[speciesIndex] +=
                precipitatedMass * cellAreaSquareMeters;
            precipitatedSolidMassKilogramsOut += precipitatedMass * cellAreaSquareMeters;
        }
    }

    if (parameters.enableSpringMouthMeltSolidification && fluidRow.canSolidifyIntoMatrix &&
        fluidRow.solidificationRatePerSecond > 0.0 && ambientTemperature < fluidRow.liquidusTemperatureKelvin) {
        const double temperatureSpan =
            std::max(fluidRow.liquidusTemperatureKelvin - fluidRow.solidusTemperatureKelvin, 1.0);
        const double undercoolingFraction =
            ambientTemperature <= fluidRow.solidusTemperatureKelvin
                ? 1.0
                : std::clamp((fluidRow.liquidusTemperatureKelvin - ambientTemperature) / temperatureSpan, 0.0, 1.0);
        const double freezeFraction =
            1.0 - std::exp(-std::min(fluidRow.solidificationRatePerSecond * undercoolingFraction * stepDeltaSeconds,
                                     maximumExponentMagnitude));
        double totalDischargedSolute = 0.0;
        for (const double soluteMass : dischargedSoluteMassPerAreaInOut) {
            totalDischargedSolute += std::max(0.0, soluteMass);
        }
        const double soluteToFluidRatio = totalDischargedSolute / dischargedFluidMassPerAreaInOut;
        const double solidifiedDensity = std::max(fluidRow.solidifiedDensityKilogramsPerCubicMeter, 1.0);
        const double maximumFreezeFluidMass =
            (computeAvailableSolidRoomMeters() * solidifiedDensity) / (1.0 + soluteToFluidRatio);
        const double frozenFluidMass =
            std::min(dischargedFluidMassPerAreaInOut * freezeFraction, maximumFreezeFluidMass);
        if (frozenFluidMass > 0.0) {
            const double trappedFraction = std::clamp(frozenFluidMass / dischargedFluidMassPerAreaInOut, 0.0, 1.0);
            double trappedSoluteSum = 0.0;
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                const double trappedSolute = dischargedSoluteMassPerAreaInOut[speciesIndex] * trappedFraction;
                dischargedSoluteMassPerAreaInOut[speciesIndex] -= trappedSolute;
                trappedSoluteSum += trappedSolute;
                localPhaseTransfersInOut.baseTransfers.solidifiedSoluteMassKilograms[speciesIndex] +=
                    trappedSolute * cellAreaSquareMeters;
            }
            const double oldSolidVolume =
                outcropSpan.solidMassKilogramsPerSquareMeter /
                std::max(static_cast<double>(outcropSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
            const double addedSolidMass = frozenFluidMass + trappedSoluteSum;
            const double addedSolidVolume = addedSolidMass / solidifiedDensity;
            dischargedFluidMassPerAreaInOut -= frozenFluidMass;
            outcropSpan.solidMassKilogramsPerSquareMeter += addedSolidMass;
            if (oldSolidVolume + addedSolidVolume > 1.0e-12) {
                outcropSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter = static_cast<float>(
                    outcropSpan.solidMassKilogramsPerSquareMeter / (oldSolidVolume + addedSolidVolume));
            }
            const double poreRoomScale = std::max(static_cast<double>(outcropSpan.porosityFraction) * thicknessMeters,
                                                  minimumFluidVolumeDepthMeters);
            const double filledFraction = std::clamp(addedSolidVolume / poreRoomScale, 0.0, 1.0);
            outcropSpan.cementationFraction =
                static_cast<float>(std::clamp(static_cast<double>(outcropSpan.cementationFraction) +
                                                  filledFraction * fluidRow.solidifiedCementationContribution,
                                              0.0, 1.0));
            outcropSpan.brittleDamageFraction = static_cast<float>(
                std::clamp(static_cast<double>(outcropSpan.brittleDamageFraction) * (1.0 - filledFraction), 0.0, 1.0));
            const double frozenKilograms = frozenFluidMass * cellAreaSquareMeters;
            localPhaseTransfersInOut.baseTransfers.solidifiedCarrierFluidMassKilograms += frozenKilograms;
            localPhaseTransfersInOut.solidifiedCarrierFluidMassByRowKilograms[fluidRowIndex] += frozenKilograms;
            solidifiedFluidMassKilogramsOut += frozenKilograms;
        }
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
