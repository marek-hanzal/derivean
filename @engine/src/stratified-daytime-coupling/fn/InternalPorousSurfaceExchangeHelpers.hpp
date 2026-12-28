#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimePhaseTransfers.hpp"
#include "stratified-daytime-coupling/schema/PorousSurfaceCouplingParameters.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

struct ColumnSurfaceInfiltrationRequest {
    bool hasSurfaceFlowRequest = false;
    std::size_t sourceFlowCellIndex = 0U;
    std::size_t targetSpanIndex = 0U;
    double requestedFluidMassKilograms = 0.0;
};

struct BankImbibitionRequest {
    std::size_t sourceFlowCellIndex = 0U;
    std::size_t targetSpanIndex = 0U;
    double requestedFluidMassKilograms = 0.0;
};

struct SpringDischargePacket {
    bool routesToSurfaceFlowCell = false;
    std::size_t targetFlowCellIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double fluidMassKilograms = 0.0;
    double fluidDensityKilogramsPerCubicMeter = 1'000.0;
    double fluidTemperatureKelvin = defaultAmbientAirTemperatureKelvin;
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount> soluteMassKilograms{};
};

[[nodiscard]] inline bool isSpanEffectivelyDry(const stratifiedContinuum::StratifiedColumnSpan& span,
                                               const stratifiedContinuum::CarrierFluidPropertyRow& fluidRow) noexcept {
    const double fluidDensity = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double fluidDepth = std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter) / fluidDensity;
    return fluidDepth <= stratifiedContinuum::minimumFluidVolumeDepthMeters;
}

[[nodiscard]] inline double computeSpanRemainingPoreMassKilogramsPerSquareMeter(
    const stratifiedContinuum::StratifiedColumnSpan& span,
    const stratifiedContinuum::CarrierFluidPropertyRow& incomingFluidRow) noexcept {
    const double thicknessMeters =
        std::max(span.topElevationMeters - span.bottomElevationMeters, stratifiedContinuum::minimumSpanThicknessMeters);
    const double totalPoreVolumeDepth = std::max(0.0, static_cast<double>(span.porosityFraction) * thicknessMeters);
    const double currentFluidDensity = std::max(incomingFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    const double currentFluidVolumeDepth =
        std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter) / currentFluidDensity;
    return std::max(0.0, totalPoreVolumeDepth - currentFluidVolumeDepth) * currentFluidDensity;
}

[[nodiscard]] inline double computeSpanHydraulicConductivityMetersPerSecond(
    const stratifiedContinuum::StratifiedColumnSpan& span,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    const stratifiedContinuum::CarrierFluidPropertyRow& fluidRow, bool useSaturatedWettingFront) noexcept {
    const auto& solidRow = stratifiedContinuum::resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
    const double intrinsicPermeability = stratifiedContinuum::computeTotalIntrinsicPermeabilitySquareMeters(
        solidRow, static_cast<double>(span.porosityFraction), static_cast<double>(span.brittleDamageFraction));
    double relativePermeability = 1.0;
    if (!useSaturatedWettingFront) {
        const double effectiveSaturation = stratifiedContinuum::computeEffectiveSaturationFraction(
            static_cast<double>(span.poreFluid.saturationFraction), solidRow.residualSaturationFraction);
        relativePermeability = stratifiedContinuum::computeMualemVanGenuchtenRelativePermeability(
            effectiveSaturation, solidRow.vanGenuchtenPoreSizeExponent);
    }
    double totalSoluteConcentration = 0.0;
    for (std::size_t speciesIndex = 0U; speciesIndex < stratifiedContinuum::maximumReactiveSoluteSpeciesCount;
         ++speciesIndex) {
        totalSoluteConcentration +=
            static_cast<double>(span.poreFluid.soluteConcentrationKilogramsPerCubicMeter[speciesIndex]);
    }
    const double viscosity = stratifiedContinuum::computeCarrierFluidDynamicViscosityPascalSeconds(
        fluidRow, static_cast<double>(span.temperatureKelvin), totalSoluteConcentration);
    const double fluidDensity = std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    return (intrinsicPermeability * relativePermeability * fluidDensity *
            catalog.surfaceGravityMetersPerSecondSquared) /
           std::max(viscosity, stratifiedContinuum::minimumDynamicViscosityPascalSeconds);
}

[[nodiscard]] inline double computeSpanCapillaryHeadMeters(
    const stratifiedContinuum::StratifiedColumnSpan& span,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    const stratifiedContinuum::CarrierFluidPropertyRow& fluidRow) noexcept {
    const auto& solidRow = stratifiedContinuum::resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
    const double effectiveSaturation = stratifiedContinuum::computeEffectiveSaturationFraction(
        static_cast<double>(span.poreFluid.saturationFraction), solidRow.residualSaturationFraction);
    return stratifiedContinuum::computeVanGenuchtenCapillaryHeadMeters(effectiveSaturation, solidRow, fluidRow);
}

// Evaluates Green-Ampt / Darcy-Richards vertical infiltration capacity [kg/m^2] from free surface water
// or rainfall of depth pondedDepthMeters into an exposed porous span during stepDeltaSeconds.
[[nodiscard]] inline double computeTopInfiltrationCapacityMassPerAreaKilogramsPerSquareMeter(
    const stratifiedContinuum::StratifiedColumnSpan& topSpan, double pondedDepthMeters,
    std::uint32_t incomingCarrierFluidRowIndex, double stepDeltaSeconds,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog) noexcept {
    if (!(stepDeltaSeconds > 0.0)) {
        return 0.0;
    }
    const auto& currentFluidRow =
        stratifiedContinuum::resolveCarrierFluidRow(catalog, topSpan.carrierFluidPropertyRowIndex);
    const bool spanDry = isSpanEffectivelyDry(topSpan, currentFluidRow);
    if (!spanDry && topSpan.carrierFluidPropertyRowIndex != incomingCarrierFluidRowIndex) {
        return 0.0;
    }
    const auto& incomingFluidRow = stratifiedContinuum::resolveCarrierFluidRow(catalog, incomingCarrierFluidRowIndex);
    const double remainingCapacityMassPerArea =
        computeSpanRemainingPoreMassKilogramsPerSquareMeter(topSpan, incomingFluidRow);
    if (!(remainingCapacityMassPerArea > 0.0)) {
        return 0.0;
    }
    const double thicknessMeters = std::max(topSpan.topElevationMeters - topSpan.bottomElevationMeters,
                                            stratifiedContinuum::minimumSpanThicknessMeters);
    const double midpointElevationMeters = 0.5 * (topSpan.bottomElevationMeters + topSpan.topElevationMeters);
    const double capillaryHeadMeters = computeSpanCapillaryHeadMeters(topSpan, catalog, incomingFluidRow);
    const double topHeadMeters = topSpan.topElevationMeters + std::max(0.0, pondedDepthMeters);
    const double spanHeadMeters = midpointElevationMeters + capillaryHeadMeters;
    const double headDropMeters = std::max(0.0, topHeadMeters - spanHeadMeters);
    const double wettingDistanceMeters = std::max(0.5 * thicknessMeters, 0.05);
    const double conductivityMetersPerSecond =
        computeSpanHydraulicConductivityMetersPerSecond(topSpan, catalog, incomingFluidRow, true);
    const double darcyVolumeDepthMeters =
        conductivityMetersPerSecond * (headDropMeters / wettingDistanceMeters) * stepDeltaSeconds;
    const double fluidDensity = std::max(incomingFluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    return std::min(remainingCapacityMassPerArea, std::max(0.0, darcyVolumeDepthMeters * fluidDensity));
}

// Applies Steefel & Lasaga (1994) atmospheric degassing/cooling mineral precipitation and optional cooling
// fracture-melt solidification on spring-mouth discharge fluid, conserving 100% of solid, per-row fluid, and solutes.
void applySpringMouthMineralAndMeltPhaseExchange(
    stratifiedContinuum::StratifiedColumnSpan& outcropSpan, double& dischargedFluidMassPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& dischargedSoluteMassPerAreaInOut,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds, double cellAreaSquareMeters,
    CoupledDaytimePhaseTransfers& localPhaseTransfersInOut, double& precipitatedSolidMassKilogramsOut,
    double& solidifiedFluidMassKilogramsOut) noexcept;

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
