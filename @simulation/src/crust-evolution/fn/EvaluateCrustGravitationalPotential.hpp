#pragma once

#include "crust-evolution/constant/CrustEvolutionConstants.hpp"
#include "crust-evolution/fn/EvaluateCrustBuoyancyAndMelting.hpp"
#include "crust-evolution/schema/CrustCellState.hpp"
#include "secular-thermal/constant/SecularThermalConstants.hpp"
#include "tectonic-plates/constant/TectonicPlateConstants.hpp"

#include <algorithm>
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
    const double sedimentMass = sanitizeNonNegativeFinite(cell.sedimentMassPerSquareMeter);
    const double felsicMass = sanitizeNonNegativeFinite(cell.continentalFelsicMassPerSquareMeter);
    const double basaltMass = sanitizeNonNegativeFinite(cell.oceanicBasaltMassPerSquareMeter);

    // Account for high-pressure metamorphic densification so buried lower-crustal roots match the same pressure
    // transitions used by subduction buoyancy (0.70 GPa garnet-in) and deep root delamination (1.6 GPa eclogitization):
    // ultra-deep felsic roots past 1.6 GPa densify toward mantle reference density (Molnar & Lyon-Caen 1988;
    // Green & Ringwood 1967), preventing unphysical quadratic H^2 GPE runaway on transient overthickened collision
    // cells.
    const double deepFelsicCapacity = std::max(
        0.0, (deepLowerCrustDelaminationPressurePascals / surfaceGravityMetersPerSecondSquared) - sedimentMass);
    const double buoyantFelsicMass = std::min(felsicMass, deepFelsicCapacity);
    const double densifiedFelsicMass = felsicMass - buoyantFelsicMass;

    const double overburdenAboveBasalt = sedimentMass + felsicMass;
    const double shallowBasaltCapacity = std::max(
        0.0, (garnetGranuliteTransitionPressurePascals / surfaceGravityMetersPerSecondSquared) - overburdenAboveBasalt);
    const double shallowBasaltMass = std::min(basaltMass, shallowBasaltCapacity);
    const double densifiedBasaltMass = basaltMass - shallowBasaltMass;

    const double sedimentThickness = sedimentMass / sedimentDensityKilogramsPerCubicMeter;
    const double buoyantFelsicThickness = buoyantFelsicMass / continentalFelsicDensityKilogramsPerCubicMeter;
    const double densifiedFelsicThickness = densifiedFelsicMass / referenceDensity;
    const double shallowBasaltThickness = shallowBasaltMass / oceanicBasaltDensityKilogramsPerCubicMeter;
    const double densifiedBasaltThickness = densifiedBasaltMass / subductedEclogiteDensityKilogramsPerCubicMeter;
    const double totalCrustMass = sedimentMass + felsicMass + basaltMass;

    // Stacked pressure integral from top (sediment -> buoyant felsic -> densified felsic -> shallow basalt ->
    // eclogitized basalt) minus Airy reference mantle column.
    double overburden = 0.0;
    double stackedPressureIntegral = 0.0;
    const auto accumulateLayer = [&](double layerMass, double layerThickness) noexcept {
        stackedPressureIntegral += (overburden + 0.5 * layerMass) * layerThickness;
        overburden += layerMass;
    };
    accumulateLayer(sedimentMass, sedimentThickness);
    accumulateLayer(buoyantFelsicMass, buoyantFelsicThickness);
    accumulateLayer(densifiedFelsicMass, densifiedFelsicThickness);
    accumulateLayer(shallowBasaltMass, shallowBasaltThickness);
    accumulateLayer(densifiedBasaltMass, densifiedBasaltThickness);
    stackedPressureIntegral *= surfaceGravityMetersPerSecondSquared;
    const double referenceMantleIntegral =
        0.5 * surfaceGravityMetersPerSecondSquared * (totalCrustMass * totalCrustMass) / referenceDensity;
    const double crustalPotential = stackedPressureIntegral - referenceMantleIntegral;

    const double temperatureDropKelvin = std::max(0.0, mantlePotentialTemperatureKelvin - surfaceTemperatureKelvin);
    const double totalCrustThickness = sedimentThickness + buoyantFelsicThickness + densifiedFelsicThickness +
                                       shallowBasaltThickness + densifiedBasaltThickness;
    const double oceanicThermalThickness =
        computeOceanicThermalLithosphereThicknessMeters(sanitizeNonNegativeFinite(cell.plateThermalAgeSeconds));
    const double continentalWeight = std::clamp((buoyantFelsicThickness + densifiedFelsicThickness) /
                                                    continentalClassificationMinimumThicknessMeters,
                                                0.0, 1.0);
    const double totalLithosphereThickness = std::lerp(
        oceanicThermalThickness, std::max(0.0, continentalThermalLithosphereThicknessMeters), continentalWeight);
    const double subCrustMantleThickness = std::max(0.0, totalLithosphereThickness - totalCrustThickness);
    const double subCrustTemperatureDropKelvin =
        totalLithosphereThickness > 0.0
            ? (temperatureDropKelvin * (subCrustMantleThickness / totalLithosphereThickness))
            : 0.0;
    // Exact combined crust + linear-geotherm mantle Airy integral against a single equal-mass reference asthenosphere
    // column (Artyushkov 1973; Fleitout & Froidevaux 1982; Turcotte & Schubert 2014 Ch. 6 §6.22):
    //   delta = alpha * dT_m,
    //   Pi = Pi_crust - (1/2) * g * M_crust * delta * h_m - (1/6) * rho_0 * g * delta * h_m^2
    //                 - (1/8) * rho_0 * g * delta^2 * h_m^2
    // Including the exact -(1/8)*rho_0*g*delta^2*h_m^2 reference-column term makes I_column - I_reference exact to all
    // orders in delta.
    const double thermalDensityAnomalyRatio =
        secularThermal::mantleThermalExpansivityPerKelvin * subCrustTemperatureDropKelvin;
    const double subCrustThicknessSquared = subCrustMantleThickness * subCrustMantleThickness;
    const double thermalPotential =
        -referenceDensity * surfaceGravityMetersPerSecondSquared *
        ((1.0 / 6.0) * thermalDensityAnomalyRatio + 0.125 * thermalDensityAnomalyRatio * thermalDensityAnomalyRatio) *
        subCrustThicknessSquared;
    const double crustalLoadOverThermalMantleTerm = -0.5 * surfaceGravityMetersPerSecondSquared * totalCrustMass *
                                                    thermalDensityAnomalyRatio * subCrustMantleThickness;
    return crustalPotential + thermalPotential + crustalLoadOverThermalMantleTerm;
}

} // namespace derivean::simulation::crustEvolution
