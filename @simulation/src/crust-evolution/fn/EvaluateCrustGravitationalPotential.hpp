#pragma once

#include "crust-evolution/fn/EvaluateCrustStratigraphy.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <cmath>

namespace derivean::simulation::crustEvolution {

// Exact Airy-compensated depth-integrated gravitational potential energy anomaly Pi [N/m]
// (Artyushkov 1973; Fleitout & Froidevaux 1982; Turcotte & Schubert 2014 Ch. 6 §6.22):
//   Pi = Pi_crust - (1/2) * g * M_crust * delta * h_m - (1/6) * rho_0 * g * delta * h_m^2
//                 - (1/8) * rho_0 * g * delta^2 * h_m^2   (delta = alpha * dT_m)
// where Pi_crust is the 5-sublayer stacked pressure integral (sediment, buoyant/densified felsic, shallow/eclogitized
// basalt) minus an equal-mass asthenosphere reference column (rho_lith = 3300 kg/m^3), h_m = max(0, h_lith - H_crust)
// is the sub-crustal thermal mantle lithosphere thickness, and the cross-term accounts for crustal overburden over
// the denser thermal mantle root. Higher Pi on ridges and elevated continents pushes outward (-grad Pi) toward basins.
[[nodiscard]] inline double computeAiryCompensatedGravitationalPotentialNewtonsPerMeter(
    const CrustCellState& cell, double mantlePotentialTemperatureKelvin, double surfaceTemperatureKelvin,
    double continentalThermalLithosphereThicknessMeters, double surfaceGravityMetersPerSecondSquared) noexcept {
    if (!std::isfinite(mantlePotentialTemperatureKelvin) || !std::isfinite(surfaceTemperatureKelvin) ||
        !std::isfinite(continentalThermalLithosphereThicknessMeters) ||
        !std::isfinite(surfaceGravityMetersPerSecondSquared) || surfaceGravityMetersPerSecondSquared <= 0.0) {
        return 0.0;
    }
    const double referenceDensity = tectonicPlates::lithosphereReferenceDensityKilogramsPerCubicMeter;
    const CrustColumnStratigraphy stratigraphy = evaluateCrustColumnStratigraphy(
        cell, mantlePotentialTemperatureKelvin, surfaceTemperatureKelvin, continentalThermalLithosphereThicknessMeters,
        surfaceGravityMetersPerSecondSquared);

    // Stacked pressure integral from top (sediment -> buoyant felsic -> densified felsic -> shallow basalt ->
    // eclogitized basalt) minus Airy reference mantle column.
    double overburden = 0.0;
    double stackedPressureIntegral = 0.0;
    const auto accumulateLayer = [&](double layerMass, double layerThickness) noexcept {
        stackedPressureIntegral += (overburden + 0.5 * layerMass) * layerThickness;
        overburden += layerMass;
    };
    accumulateLayer(stratigraphy.sedimentMassPerSquareMeter, stratigraphy.sedimentThicknessMeters);
    accumulateLayer(stratigraphy.buoyantFelsicMassPerSquareMeter, stratigraphy.buoyantFelsicThicknessMeters);
    accumulateLayer(stratigraphy.densifiedFelsicMassPerSquareMeter, stratigraphy.densifiedFelsicThicknessMeters);
    accumulateLayer(stratigraphy.shallowBasaltMassPerSquareMeter, stratigraphy.shallowBasaltThicknessMeters);
    accumulateLayer(stratigraphy.densifiedBasaltMassPerSquareMeter, stratigraphy.densifiedBasaltThicknessMeters);
    stackedPressureIntegral *= surfaceGravityMetersPerSecondSquared;
    const double totalCrustMass = stratigraphy.totalCrustMassPerSquareMeter;
    const double referenceMantleIntegral =
        0.5 * surfaceGravityMetersPerSecondSquared * (totalCrustMass * totalCrustMass) / referenceDensity;
    const double crustalPotential = stackedPressureIntegral - referenceMantleIntegral;

    // Exact combined crust + linear-geotherm mantle Airy integral against a single equal-mass reference asthenosphere
    // column (Artyushkov 1973; Fleitout & Froidevaux 1982; Turcotte & Schubert 2014 Ch. 6 §6.22):
    //   delta = alpha * dT_m,
    //   Pi = Pi_crust - (1/2) * g * M_crust * delta * h_m - (1/6) * rho_0 * g * delta * h_m^2
    //                 - (1/8) * rho_0 * g * delta^2 * h_m^2
    // Including the exact -(1/8)*rho_0*g*delta^2*h_m^2 reference-column term makes I_column - I_reference exact to all
    // orders in delta.
    const double thermalDensityAnomalyRatio =
        secularThermal::mantleThermalExpansivityPerKelvin * stratigraphy.subCrustTemperatureDropKelvin;
    const double subCrustThickness = stratigraphy.subCrustMantleThicknessMeters;
    const double subCrustThicknessSquared = subCrustThickness * subCrustThickness;
    const double thermalPotential =
        -referenceDensity * surfaceGravityMetersPerSecondSquared *
        ((1.0 / 6.0) * thermalDensityAnomalyRatio + 0.125 * thermalDensityAnomalyRatio * thermalDensityAnomalyRatio) *
        subCrustThicknessSquared;
    const double crustalLoadOverThermalMantleTerm =
        -0.5 * surfaceGravityMetersPerSecondSquared * totalCrustMass * thermalDensityAnomalyRatio * subCrustThickness;
    return crustalPotential + thermalPotential + crustalLoadOverThermalMantleTerm;
}

} // namespace derivean::simulation::crustEvolution
