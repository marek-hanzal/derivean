#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/schema/MantleCrustThermalCoupling.hpp"
#include "gravity/constant/StandardGravity.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "secular-thermal/fn/EvaluateMantleEnthalpy.hpp"
#include "secular-thermal/schema/SecularThermalCellState.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <span>

namespace derivean::simulation::crustEvolution {

// Reconstruct the Moho interface temperature T_Moho = T_c + q_basal * R_half_crust and its 2-resistor thermal network
// matching SolveImplicitCrustAndSurfaceSkin.cpp (deduplication deferred post-#399 while secular-thermal is frozen in
// Wave 1). Satisfies the lumped 2-resistor steady internal-heating identity T_Moho = 2*T_c - T_s - A*h^2/(2k) (the
// continuum volume average T_bar uses 1/6 rather than 1/2 because lumped midpoint T_c sits +A*h^2/(6k) above T_bar),
// stays 2nd-law bounded in [min(T_c, T_m), max(T_c, T_m)], and returns NaN on any non-finite or negative input.
[[nodiscard]] inline double evaluateCrustMohoThermalNetworkKelvin(
    double surfaceTemperatureKelvin, double crustMeanTemperatureKelvin, double upperMantleTemperatureKelvin,
    double basaltThicknessMeters, double felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt,
    double surfaceGravityMetersPerSecondSquared, double& halfCrustResistanceSquareMeterKelvinPerWattOutput,
    double& subCrustMantleResistanceSquareMeterKelvinPerWattOutput,
    double& bareMantleResistanceSquareMeterKelvinPerWattOutput) noexcept {
    halfCrustResistanceSquareMeterKelvinPerWattOutput = 0.0;
    subCrustMantleResistanceSquareMeterKelvinPerWattOutput = 0.0;
    bareMantleResistanceSquareMeterKelvinPerWattOutput = 0.0;
    if (!std::isfinite(surfaceTemperatureKelvin) || surfaceTemperatureKelvin < 0.0 ||
        !std::isfinite(crustMeanTemperatureKelvin) || crustMeanTemperatureKelvin < 0.0 ||
        !std::isfinite(upperMantleTemperatureKelvin) || upperMantleTemperatureKelvin < 0.0 ||
        !std::isfinite(basaltThicknessMeters) || basaltThicknessMeters < 0.0 ||
        !std::isfinite(felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt) ||
        felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt < 0.0 ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared < 0.0) {
        return std::numeric_limits<double>::quiet_NaN();
    }
    if (crustMeanTemperatureKelvin <= 0.0) {
        return 0.0;
    }
    if (upperMantleTemperatureKelvin <= 0.0 ||
        (basaltThicknessMeters <= 0.0 && felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt <= 0.0)) {
        return crustMeanTemperatureKelvin;
    }

    const double upperTemperature =
        std::max(secularThermal::minimumPhysicalTemperatureKelvin, upperMantleTemperatureKelvin);
    const double crustTemperature =
        std::max(secularThermal::minimumPhysicalTemperatureKelvin, crustMeanTemperatureKelvin);
    const double upperMeltFraction = secularThermal::computeMantleMeltFraction(upperTemperature);
    const auto exchangeParameters = secularThermal::buildMantleSurfaceExchangeParameters(
        upperTemperature, upperMeltFraction, surfaceGravityMetersPerSecondSquared);
    constexpr double minimumConductiveConductance = secularThermal::lithosphereThermalConductivityWattsPerMeterKelvin /
                                                    secularThermal::maximumThermalLithosphereThicknessMeters;
    const double referenceSurfaceTemperature =
        std::max(secularThermal::minimumPhysicalTemperatureKelvin, surfaceTemperatureKelvin);
    const double mantleSurfaceDelta = upperTemperature - referenceSurfaceTemperature;
    double subCrustMantleConductance = minimumConductiveConductance;
    if (mantleSurfaceDelta > 1.0) {
        const double bareFlux = secularThermal::evaluateMantleGeothermalHeatFlux(
            exchangeParameters, referenceSurfaceTemperature, std::numeric_limits<double>::infinity());
        subCrustMantleConductance = std::max(minimumConductiveConductance, bareFlux / mantleSurfaceDelta);
    } else if (upperTemperature > secularThermal::minimumPhysicalTemperatureKelvin + 1.0) {
        const double bareFlux = secularThermal::evaluateMantleGeothermalHeatFlux(
            exchangeParameters, upperTemperature - 1.0, std::numeric_limits<double>::infinity());
        subCrustMantleConductance = std::max(minimumConductiveConductance, bareFlux);
    }

    const double bareMantleResistance = 1.0 / subCrustMantleConductance;
    bareMantleResistanceSquareMeterKelvinPerWattOutput = bareMantleResistance;
    const double convectiveBoundaryThicknessMeters =
        secularThermal::lithosphereThermalConductivityWattsPerMeterKelvin * bareMantleResistance;
    const double conductiveBasaltThicknessMeters = std::min(basaltThicknessMeters, convectiveBoundaryThicknessMeters);
    const double solidCrustResistance =
        (conductiveBasaltThicknessMeters / oceanicBasaltThermalConductivityWattsPerMeterKelvin) +
        felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt;
    const double gravityRatio = surfaceGravityMetersPerSecondSquared / gravity::standardGravityMetersPerSecondSquared;
    const double magmaGravityScale = gravityRatio > 0.0 ? (gravityRatio == 1.0 ? 1.0 : std::cbrt(gravityRatio)) : 0.0;
    const double crustMeltFraction = secularThermal::computeMantleMeltFraction(crustTemperature);
    const double crustMagmaConductance =
        magmaGravityScale * secularThermal::computeMagmaOceanCouplingWeight(crustMeltFraction) *
        secularThermal::magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin;
    const double halfCrustConductance =
        (solidCrustResistance > 0.0 ? (2.0 / solidCrustResistance) : 0.0) + 2.0 * crustMagmaConductance;
    if (!std::isfinite(halfCrustConductance) || halfCrustConductance <= 0.0) {
        return crustMeanTemperatureKelvin;
    }

    halfCrustResistanceSquareMeterKelvinPerWattOutput = 1.0 / halfCrustConductance;
    subCrustMantleResistanceSquareMeterKelvinPerWattOutput =
        std::max(0.0, bareMantleResistance - (conductiveBasaltThicknessMeters /
                                              secularThermal::lithosphereThermalConductivityWattsPerMeterKelvin));
    const double interfaceWeight =
        halfCrustResistanceSquareMeterKelvinPerWattOutput /
        (halfCrustResistanceSquareMeterKelvinPerWattOutput + subCrustMantleResistanceSquareMeterKelvinPerWattOutput);
    return crustMeanTemperatureKelvin + interfaceWeight * (upperMantleTemperatureKelvin - crustMeanTemperatureKelvin);
}

[[nodiscard]] inline double computeCrustMohoTemperatureKelvin(
    double surfaceTemperatureKelvin, double crustMeanTemperatureKelvin, double upperMantleTemperatureKelvin,
    double basaltThicknessMeters, double felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    double halfCrustResistance = 0.0;
    double subCrustMantleResistance = 0.0;
    double bareMantleResistance = 0.0;
    return evaluateCrustMohoThermalNetworkKelvin(
        surfaceTemperatureKelvin, crustMeanTemperatureKelvin, upperMantleTemperatureKelvin, basaltThicknessMeters,
        felsicAndSedimentThermalResistanceSquareMeterKelvinPerWatt, surfaceGravityMetersPerSecondSquared,
        halfCrustResistance, subCrustMantleResistance, bareMantleResistance);
}

// Smooth concave 1-20 GPa anhydrous basalt/eclogite solidus (Cohen, Ito & Kennedy 1967; Pertermann & Hirschmann 2003;
// Yasuda, Fujii & Kurita 1994). Holds 1,438 K operational floor for P < 1 GPa and extrapolates monotonically > 20 GPa.
[[nodiscard]] inline double computeDryMaficRootAnatexisSolidusTemperatureKelvin(double basePressurePascals) noexcept {
    if (!std::isfinite(basePressurePascals) || basePressurePascals <= arclogiteTransitionPressurePascals) {
        return maficRootDryAnatexisSolidusAtOneGigapascalKelvin;
    }
    const double normalizedPressure = basePressurePascals / arclogiteTransitionPressurePascals;
    return maficRootDryAnatexisSolidusAtOneGigapascalKelvin +
           maficRootDryAnatexisSolidusPressureScaleKelvin *
               (std::pow(normalizedPressure, maficRootDryAnatexisSolidusPressureExponent) - 1.0);
}

// Smooth pressure-narrowing anhydrous basalt/eclogite melting interval matching Cohen et al. (1967) (225 K @ 1 GPa),
// Pertermann & Hirschmann (2003) (~181-210 K @ 2-3 GPa), and Yasuda et al. (1994) (<140 K @ 5 GPa, <100 K @ 20 GPa).
[[nodiscard]] inline double computeDryMaficRootMeltingIntervalKelvin(double basePressurePascals) noexcept {
    if (!std::isfinite(basePressurePascals) || basePressurePascals <= arclogiteTransitionPressurePascals) {
        return maficRootDryAnatexisSolidusLiquidusIntervalKelvin;
    }
    const double normalizedExcess = (basePressurePascals - arclogiteTransitionPressurePascals) /
                                    maficRootDryAnatexisIntervalNarrowingPressureScalePascals;
    const double narrowingSpan =
        maficRootDryAnatexisSolidusLiquidusIntervalKelvin - maficRootDryAnatexisHighPressureIntervalFloorKelvin;
    return maficRootDryAnatexisHighPressureIntervalFloorKelvin +
           narrowingSpan / (1.0 + normalizedExcess * normalizedExcess);
}

[[nodiscard]] inline double computeDryMaficRootLiquidusTemperatureKelvin(double basePressurePascals) noexcept {
    return computeDryMaficRootAnatexisSolidusTemperatureKelvin(basePressurePascals) +
           computeDryMaficRootMeltingIntervalKelvin(basePressurePascals);
}

// Dry partial melt fraction F_dry in [0, 1] across T_solidus(P)..T_liquidus(P), C^0 at both endpoints.
[[nodiscard]] inline double computeDryMaficRootPartialMeltFraction(double maficRootTemperatureKelvin,
                                                                   double basePressurePascals) noexcept {
    if (!std::isfinite(maficRootTemperatureKelvin) || !std::isfinite(basePressurePascals)) {
        return 0.0;
    }
    const double solidusTemperatureKelvin = computeDryMaficRootAnatexisSolidusTemperatureKelvin(basePressurePascals);
    const double meltingIntervalKelvin = computeDryMaficRootMeltingIntervalKelvin(basePressurePascals);
    return std::clamp((maficRootTemperatureKelvin - solidusTemperatureKelvin) / meltingIntervalKelvin, 0.0, 1.0);
}

// Continuous dry supersolidus intracrustal felsic extraction fraction (C^0 at solidus, peaking at 0.40, #405 closure).
[[nodiscard]] inline double computeMaficRootAnatecticFelsicFraction(double maficRootTemperatureKelvin,
                                                                    double basePressurePascals) noexcept {
    const double dryPartialMeltFraction =
        computeDryMaficRootPartialMeltFraction(maficRootTemperatureKelvin, basePressurePascals);
    if (dryPartialMeltFraction <= 0.0) {
        return 0.0;
    }
    const double normalizedToSilicicPeak = dryPartialMeltFraction / maficRootAnatexisSilicicPeakMeltFraction;
    const double silicicExtractionWeight = normalizedToSilicicPeak * std::exp(1.0 - normalizedToSilicicPeak);
    return maficRootAnatexisMaximumFelsicConversionFraction * std::clamp(silicicExtractionWeight, 0.0, 1.0);
}

// Exact closed-form generalized Bernoulli ODE removed fraction for pure/mixed columns with fixed excess overburden
// P_fixed >= 0 and retained intracrustal melt fraction f in [0, 1): semigroup-exact & cancellation-free via expm1.
[[nodiscard]] inline double computePressureDelaminationRemovedFraction(
    double totalExcessPressurePascals, double removableLayerPressurePascals, double retainedMeltFraction,
    double excessPressureScalePascals, double delaminationTimescaleSeconds, double subcycleDeltaSeconds,
    double solidRheologicalFraction) noexcept {
    if (!std::isfinite(totalExcessPressurePascals) || totalExcessPressurePascals <= 0.0 ||
        !std::isfinite(removableLayerPressurePascals) || removableLayerPressurePascals <= 0.0 ||
        !std::isfinite(retainedMeltFraction) || !std::isfinite(excessPressureScalePascals) ||
        excessPressureScalePascals <= 0.0 || !std::isfinite(delaminationTimescaleSeconds) ||
        delaminationTimescaleSeconds <= 0.0 || !std::isfinite(subcycleDeltaSeconds) || subcycleDeltaSeconds <= 0.0 ||
        !std::isfinite(solidRheologicalFraction) || solidRheologicalFraction <= 0.0) {
        return 0.0;
    }
    const double removablePressure = std::min(totalExcessPressurePascals, removableLayerPressurePascals);
    const double fixedExcessPressure = std::max(0.0, totalExcessPressurePascals - removablePressure);
    const double safeRetainedFraction = std::clamp(retainedMeltFraction, 0.0, 1.0);
    const double constantRateFactor =
        1.0 + (fixedExcessPressure + safeRetainedFraction * removablePressure) / excessPressureScalePascals;
    const double quadraticRateFactor = ((1.0 - safeRetainedFraction) * removablePressure) / excessPressureScalePascals;
    const double scaledDuration = constantRateFactor * (subcycleDeltaSeconds / delaminationTimescaleSeconds) *
                                  std::clamp(solidRheologicalFraction, 0.0, 1.0);
    const double decayFactor =
        (std::isinf(scaledDuration) || scaledDuration >= 40.0) ? 1.0 : -std::expm1(-scaledDuration);
    return ((constantRateFactor + quadraticRateFactor) * decayFactor) /
           (constantRateFactor + quadraticRateFactor * decayFactor);
}

[[nodiscard]] inline bool areCrustThermalCellsValid(
    std::span<const secularThermal::SecularThermalCellState> thermalCells) noexcept {
    for (const auto& thermalCell : thermalCells) {
        if (!std::isfinite(thermalCell.mantlePotentialTemperatureKelvin) ||
            thermalCell.mantlePotentialTemperatureKelvin < 0.0 ||
            !std::isfinite(thermalCell.surfaceTemperatureKelvin) || thermalCell.surfaceTemperatureKelvin < 0.0 ||
            !std::isfinite(thermalCell.mantleMeltFraction) ||
            !std::isfinite(thermalCell.geothermalHeatFluxWattsPerSquareMeter) ||
            !std::isfinite(thermalCell.mantleToCrustHeatFluxWattsPerSquareMeter) ||
            !std::isfinite(thermalCell.thermalLithosphereThicknessMeters) ||
            thermalCell.thermalLithosphereThicknessMeters < 0.0 ||
            !std::isfinite(thermalCell.mantleUpwellingVelocityMetersPerSecond)) {
            return false;
        }
    }
    return true;
}

[[nodiscard]] inline bool areCoupledMantleReservoirsValid(std::size_t cellCount,
                                                          const MantleCrustThermalCoupling& coupling) noexcept {
    if (!std::isfinite(coupling.lowerMantleColumnMassKilogramsPerSquareMeter) ||
        coupling.lowerMantleColumnMassKilogramsPerSquareMeter <= 0.0 ||
        !std::isfinite(coupling.instantaneousRadiogenicPowerWattsPerKilogram) ||
        coupling.instantaneousRadiogenicPowerWattsPerKilogram < 0.0 ||
        coupling.upperMantleColumnMassesKilogramsPerSquareMeter.size() != cellCount ||
        coupling.upperMantleEnthalpiesJoulesPerSquareMeter.size() != cellCount ||
        coupling.upperMantleRadiogenicMassesPerSquareMeter.size() != cellCount ||
        coupling.lowerMantleRadiogenicMassesPerSquareMeter.size() != cellCount) {
        return false;
    }
    for (std::size_t cellIndex = 0U; cellIndex < cellCount; ++cellIndex) {
        const double upperMass = coupling.upperMantleColumnMassesKilogramsPerSquareMeter[cellIndex];
        const double upperEnthalpy = coupling.upperMantleEnthalpiesJoulesPerSquareMeter[cellIndex];
        const double upperRadiogenic = coupling.upperMantleRadiogenicMassesPerSquareMeter[cellIndex];
        const double lowerRadiogenic = coupling.lowerMantleRadiogenicMassesPerSquareMeter[cellIndex];
        if (!std::isfinite(upperMass) || upperMass <= 0.0 || !std::isfinite(upperEnthalpy) || upperEnthalpy <= 0.0 ||
            !std::isfinite(upperRadiogenic) || upperRadiogenic < 0.0 || !std::isfinite(lowerRadiogenic) ||
            lowerRadiogenic < 0.0) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::simulation::crustEvolution
