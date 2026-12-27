#include "column-hydrosphere/fn/EvaluateColumnSeaIceInternal.hpp"

#include "column-hydrosphere/constant/ColumnHydrosphereConstants.hpp"
#include "math/fn/Smoothstep.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnHydrosphere::detail {

ColumnSeaIceSample evaluateColumnSeaIceAtTemperature(double waterMassKilograms, double cellAreaSquareMeters,
                                                     bool molten, double surfaceTemperatureKelvin,
                                                     double basalHeatFluxWattsPerSquareMeter,
                                                     double temperateOceanCirculation,
                                                     double oceanBasalHeatFluxWattsPerSquareMeter) noexcept {
    if (!(waterMassKilograms > 0.0) || !(cellAreaSquareMeters > 0.0) || molten ||
        surfaceTemperatureKelvin >= seaIceFreezingOnsetTemperatureKelvin) {
        return {};
    }
    const double iceFraction =
        1.0 - math::evaluateSmoothStep(seaIceFullCoverTemperatureKelvin, seaIceFreezingOnsetTemperatureKelvin,
                                       surfaceTemperatureKelvin);
    const double freezingDeltaKelvin = std::max(0.0, seaIceFreezingOnsetTemperatureKelvin - surfaceTemperatureKelvin);
    const double basalHeatFlux =
        std::max(basalHeatFluxWattsPerSquareMeter, minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter);
    const double localOceanHeatFlux = std::isfinite(oceanBasalHeatFluxWattsPerSquareMeter)
                                          ? std::max(0.0, oceanBasalHeatFluxWattsPerSquareMeter)
                                          : temperatePolarOceanHeatFluxWattsPerSquareMeter;
    const double effectiveEquilibriumHeatFlux =
        basalHeatFlux +
        (localOceanHeatFlux + seaIceSeasonalSurfaceAblationHeatFluxWattsPerSquareMeter) * temperateOceanCirculation;
    // Two-layer Maykut & Untersteiner (1971, JGR 76(6):1550-1575) / Warren et al. (1999) snow-insulated conductive
    // equilibrium balanced against basal oceanic heat, seasonal summer ablation, and Kwok et al. (2004) / Hibler
    // (1979) temperate wind/gyre pack-ice export (vanishing identically in Snowball Earth as temperateOceanCirculation
    // -> 0):
    //   k_ice * dT / (h + h_snow(h) * k_ice / k_snow) = F_total + (rho_ice * L_f / tau_export) * c_ocean * h
    // Closed-form cancellation-free positive root max(h_thin, h_thick), C^0 continuous and strictly non-increasing in
    // surfaceTemperatureKelvin.
    constexpr double iceToSnowConductivityRatio =
        seaIceThermalConductivityWattsPerMeterKelvin / seaIceSnowThermalConductivityWattsPerMeterKelvin;
    constexpr double snowResistanceSlope = seaIceSnowToIceThicknessRatio * iceToSnowConductivityRatio;
    constexpr double saturatedSnowIceEquivalentMeters =
        seaIceMaximumSnowBlanketThicknessMeters * iceToSnowConductivityRatio;
    const double exportFluxPerMeterThickness =
        ((seaIceDensityKilogramsPerCubicMeter * waterLatentHeatOfFusionJoulesPerKilogram) /
         seaIceTemperateDriftExportTimescaleSeconds) *
        temperateOceanCirculation;
    const double conductiveDemandWattsPerMeter = seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin;
    const double reducedThinDemand = conductiveDemandWattsPerMeter / (1.0 + snowResistanceSlope);
    const double thinDiscriminant = effectiveEquilibriumHeatFlux * effectiveEquilibriumHeatFlux +
                                    4.0 * exportFluxPerMeterThickness * reducedThinDemand;
    const double snowInsulatedThinThicknessMeters =
        (2.0 * reducedThinDemand) / (effectiveEquilibriumHeatFlux + std::sqrt(std::max(thinDiscriminant, 0.0)));
    const double thickResidualDemand =
        conductiveDemandWattsPerMeter - effectiveEquilibriumHeatFlux * saturatedSnowIceEquivalentMeters;
    double snowInsulatedThickThicknessMeters = 0.0;
    if (thickResidualDemand > 0.0) {
        const double thickLinearTerm =
            effectiveEquilibriumHeatFlux + exportFluxPerMeterThickness * saturatedSnowIceEquivalentMeters;
        const double thickDiscriminant =
            thickLinearTerm * thickLinearTerm + 4.0 * exportFluxPerMeterThickness * thickResidualDemand;
        snowInsulatedThickThicknessMeters =
            (2.0 * thickResidualDemand) / (thickLinearTerm + std::sqrt(std::max(thickDiscriminant, 0.0)));
    }
    const double equilibriumThicknessMeters =
        std::max(snowInsulatedThinThicknessMeters, snowInsulatedThickThicknessMeters);
    const double targetIceMass =
        iceFraction * seaIceDensityKilogramsPerCubicMeter * cellAreaSquareMeters * equilibriumThicknessMeters;
    const double clampedIceMass = std::min(waterMassKilograms, std::max(0.0, targetIceMass));
    if (clampedIceMass > 0.0 && iceFraction > 0.0) {
        return ColumnSeaIceSample{.iceMassKilograms = clampedIceMass, .iceFraction = iceFraction};
    }
    return {};
}

ColumnSeaIceSample evaluateColumnSeaIceOverDuration(double waterMassKilograms, double cellAreaSquareMeters, bool molten,
                                                    double surfaceTemperatureKelvin,
                                                    double basalHeatFluxWattsPerSquareMeter,
                                                    double temperateOceanCirculation,
                                                    double oceanBasalHeatFluxWattsPerSquareMeter,
                                                    double priorIceMassKilograms, double priorIceFraction,
                                                    double durationSeconds) noexcept {
    const ColumnSeaIceSample equilibrium = evaluateColumnSeaIceAtTemperature(
        waterMassKilograms, cellAreaSquareMeters, molten, surfaceTemperatureKelvin, basalHeatFluxWattsPerSquareMeter,
        temperateOceanCirculation, oceanBasalHeatFluxWattsPerSquareMeter);
    if (!(durationSeconds > 0.0) || !std::isfinite(durationSeconds)) {
        return equilibrium;
    }
    if (!(waterMassKilograms > 0.0) || !(cellAreaSquareMeters > 0.0) || molten) {
        return {};
    }

    const double currentIceMass = std::clamp(priorIceMassKilograms, 0.0, waterMassKilograms);
    const double currentIceFraction =
        currentIceMass > 0.0
            ? (priorIceFraction > 0.0 ? std::clamp(priorIceFraction, 0.0, 1.0)
                                      : (equilibrium.iceFraction > 0.0 ? equilibrium.iceFraction : 1.0))
            : 0.0;

    const double iceMassPerMeterThickness = cellAreaSquareMeters * seaIceDensityKilogramsPerCubicMeter;
    const double currentFloeThicknessMeters = (currentIceFraction > 0.0 && iceMassPerMeterThickness > 0.0)
                                                  ? (currentIceMass / (currentIceFraction * iceMassPerMeterThickness))
                                                  : 0.0;
    constexpr double iceToSnowConductivityRatio =
        seaIceThermalConductivityWattsPerMeterKelvin / seaIceSnowThermalConductivityWattsPerMeterKelvin;
    const double currentSnowBlanketMeters =
        std::min(seaIceMaximumSnowBlanketThicknessMeters, seaIceSnowToIceThicknessRatio * currentFloeThicknessMeters);
    const double effectiveConductionThicknessMeters =
        std::max(currentFloeThicknessMeters + currentSnowBlanketMeters * iceToSnowConductivityRatio,
                 seaIceMinimumLeadConductionThicknessMeters);

    // Partition Stefan (1891) / Maykut (1978) / Hibler (1979, Section 4, Eq. 6) freezing strictly into open-lead
    // consolidation (A_lead = max(0, A_eq - A_c), integrating dA/dt = (f(0)/h_0)*(A_eq - A) analytically over
    // durationSeconds so open-water freeze-up is independent of step size) plus conductive thickening of existing
    // floes (A_c at max(h_c, h_lead)) and time-averaged newly consolidated ice (meanNewIceArea at h_0). Both mass
    // bounds are strictly monotonically non-increasing in surfaceTemperatureKelvin for coupled fusion bisection.
    const double freezingDeltaKelvin = std::max(0.0, seaIceFreezingOnsetTemperatureKelvin - surfaceTemperatureKelvin);
    const double warmingDeltaKelvin = std::max(0.0, surfaceTemperatureKelvin - seaIceFreezingOnsetTemperatureKelvin);
    const double basalHeatFlux =
        std::max(basalHeatFluxWattsPerSquareMeter, minimumGeothermalIceBaseHeatFluxWattsPerSquareMeter);
    const double localOceanHeatFlux = std::isfinite(oceanBasalHeatFluxWattsPerSquareMeter)
                                          ? std::max(0.0, oceanBasalHeatFluxWattsPerSquareMeter)
                                          : temperatePolarOceanHeatFluxWattsPerSquareMeter;
    const double effectiveEquilibriumHeatFlux =
        basalHeatFlux +
        (localOceanHeatFlux + seaIceSeasonalSurfaceAblationHeatFluxWattsPerSquareMeter) * temperateOceanCirculation;

    const double inverseVolumetricFusionLatentHeat =
        1.0 / (seaIceDensityKilogramsPerCubicMeter * waterLatentHeatOfFusionJoulesPerKilogram);
    const double openLeadAreaFraction = std::max(0.0, equilibrium.iceFraction - currentIceFraction);
    const double openLeadFreezingFluxWattsPerSquareMeter =
        (seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin) /
        seaIceMinimumLeadConductionThicknessMeters;
    const double existingFloeFreezingFluxWattsPerSquareMeter =
        (seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin) / effectiveConductionThicknessMeters;
    const double newIceThickeningFluxWattsPerSquareMeter =
        (seaIceThermalConductivityWattsPerMeterKelvin * freezingDeltaKelvin) / seaIceCoverConsolidationThicknessMeters;

    const double leadConsolidationDimensionlessRate =
        (openLeadFreezingFluxWattsPerSquareMeter * durationSeconds * inverseVolumetricFusionLatentHeat) /
        seaIceCoverConsolidationThicknessMeters;
    const double leadClosingFactor = -std::expm1(-leadConsolidationDimensionlessRate);
    const double leadCloseFractionDelta = openLeadAreaFraction * leadClosingFactor;
    const double newlyConsolidatedMeanAreaWeight =
        leadConsolidationDimensionlessRate <= 1.0e-5
            ? (0.5 * leadConsolidationDimensionlessRate -
               (leadConsolidationDimensionlessRate * leadConsolidationDimensionlessRate) / 6.0 +
               (leadConsolidationDimensionlessRate * leadConsolidationDimensionlessRate *
                leadConsolidationDimensionlessRate) /
                   24.0)
            : (1.0 - (leadClosingFactor / leadConsolidationDimensionlessRate));
    const double newlyConsolidatedMeanAreaFraction =
        openLeadAreaFraction * std::clamp(newlyConsolidatedMeanAreaWeight, 0.0, 1.0);

    const double maximumFreezeThicknessMeters =
        seaIceCoverConsolidationThicknessMeters * leadCloseFractionDelta +
        (currentIceFraction * existingFloeFreezingFluxWattsPerSquareMeter +
         newlyConsolidatedMeanAreaFraction * newIceThickeningFluxWattsPerSquareMeter) *
            durationSeconds * inverseVolumetricFusionLatentHeat;
    const double maximumFreezeMassKilograms = maximumFreezeThicknessMeters * iceMassPerMeterThickness;

    const double maximumMeltingFluxWattsPerSquareMeter =
        effectiveEquilibriumHeatFlux +
        seaIceAirSeaHeatTransferCoefficientWattsPerSquareMeterKelvin * warmingDeltaKelvin;
    const double maximumMeltThicknessMeters =
        maximumMeltingFluxWattsPerSquareMeter * durationSeconds * inverseVolumetricFusionLatentHeat;

    // Exact closed-form Hibler (1979, Section 4, Eq. 6) coupled melting semigroup for dH/dt = -A * f_melt and
    // dA/dt = (A / (2 * H)) * (dH/dt): sqrt(M / M_c) = max(0, 1 - dh_melt / (2 * h_c)), guaranteeing monotone floe
    // thinning, exact step-refinement invariance, and strict non-increasing monotonicity in surfaceTemperatureKelvin.
    double lowerMassBoundKilograms = 0.0;
    if (currentIceMass > 0.0 && currentFloeThicknessMeters > 0.0) {
        const double meltRetentionRatio =
            std::max(0.0, 1.0 - maximumMeltThicknessMeters / (2.0 * currentFloeThicknessMeters));
        lowerMassBoundKilograms = currentIceMass * meltRetentionRatio * meltRetentionRatio;
    }
    const double upperMassBoundKilograms = std::min(waterMassKilograms, currentIceMass + maximumFreezeMassKilograms);
    const double nextIceMassKilograms =
        std::clamp(equilibrium.iceMassKilograms, lowerMassBoundKilograms, upperMassBoundKilograms);
    if (!(nextIceMassKilograms > 0.0)) {
        return {};
    }

    double nextIceFraction = [&]() {
        if (equilibrium.iceFraction >= currentIceFraction) {
            return std::clamp(currentIceFraction + leadCloseFractionDelta, 0.0, 1.0);
        }
        const double meltCoverScaleThicknessMeters =
            std::max(currentFloeThicknessMeters, seaIceCoverConsolidationThicknessMeters);
        const double exponentialCoverDecayFraction =
            currentIceFraction * std::exp(-maximumMeltThicknessMeters / (2.0 * meltCoverScaleThicknessMeters));
        double decayedFraction = exponentialCoverDecayFraction;
        if (nextIceMassKilograms < currentIceMass && currentIceMass > 0.0) {
            const double hiblerMeltFraction = currentIceFraction * std::sqrt(nextIceMassKilograms / currentIceMass);
            decayedFraction = std::min(hiblerMeltFraction, exponentialCoverDecayFraction);
        }
        return std::clamp(std::max(equilibrium.iceFraction, decayedFraction), 0.0, 1.0);
    }();
    if (!(nextIceFraction > 0.0)) {
        nextIceFraction = std::clamp(
            (nextIceMassKilograms / iceMassPerMeterThickness) / seaIceCoverConsolidationThicknessMeters, 1.0e-12, 1.0);
    }
    return ColumnSeaIceSample{.iceMassKilograms = nextIceMassKilograms, .iceFraction = nextIceFraction};
}

} // namespace derivean::simulation::columnHydrosphere::detail
