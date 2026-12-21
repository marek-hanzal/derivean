#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnFlexure {

// Computes effective elastic thickness T_e [m] of oceanic and continental lithosphere (Watts 2001; Burov & Diament
// 1995, JGR 100(B3), 3905-3927):
//  - Oceanic lithosphere tracks the 450 C (723.15 K) olivine elastic-core isotherm (~3 km at ridges, ~30-35 km old).
//  - Continental lithosphere couples/decouples upper-crust quartz elastic layer (623.15 K BDT) and sub-Moho mantle
//    elastic core smoothly across Moho temperature via Burov & Diament (1995) Eq. 9:
//      T_e,decoupled = (h_c^3 + h_m^3)^(1/3)   (hot orogens / rifts -> ~12-20 km)
//      T_e,coupled   = h_c + h_m               (cold cratonic shields -> ~45-65 km)
[[nodiscard]] inline double computeEffectiveElasticThicknessMeters(const planetColumns::PlanetColumns& columns,
                                                                   std::uint32_t columnIndex) noexcept {
    const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
    const double solidFraction = 1.0 - columnThermal::smoothMeltMobilityFactor(liquidFraction);
    if (!(solidFraction > 1.0e-4)) {
        return 0.0;
    }

    const double keelThicknessMeters = columns.cratonicKeelThicknessMeters[columnIndex];
    const double cratonicDehydrationFraction =
        keelThicknessMeters / (keelThicknessMeters + columnTectonics::cratonicKeelStiffeningScaleMeters);
    const double mantleElasticIsothermKelvin =
        oceanicElasticIsothermKelvin + dryCratonicKeelElasticIsothermBoostKelvin * cratonicDehydrationFraction;

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    if (surfaceTemperature >= mantleElasticIsothermKelvin || mantleTemperature <= surfaceTemperature + 1.0) {
        return 0.0;
    }

    // Full Jordan (1978) cratonic tectosphere thermal depth H_L + H_keel (~60-95 km ocean, ~180-260 km Archean
    // shields) yields Jaupart & Mareschal (2003) cratonic Moho temperatures (~400-450 C) and Burov & Diament (1995)
    // shield elastic thicknesses (50-75 km) while hot thickened 55+ km orogens decouple via radiogenic Moho heating.
    const double thermalLidMeters =
        std::max(columns.lithosphereThicknessMeters[columnIndex] + keelThicknessMeters, 0.0);
    const double olivineFraction = std::clamp(
        (mantleElasticIsothermKelvin - surfaceTemperature) / (mantleTemperature - surfaceTemperature), 0.0, 1.0);
    const double oceanicElasticThickness = solidFraction * thermalLidMeters * olivineFraction;

    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(felsicThickness > 10.0)) {
        return std::clamp(oceanicElasticThickness, 0.0, maximumEffectiveElasticThicknessMeters);
    }

    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double totalCrustThickness = basaltThickness + felsicThickness;
    const double felsicFraction = std::clamp(felsicThickness / std::max(totalCrustThickness, 1.0), 0.0, 1.0);

    const auto brittleSupport = planetColumns::computeContinentalBrittleSupport(columns, columnIndex);
    const double crustElasticMeters = solidFraction * brittleSupport.brittleCrustThicknessMeters;

    const double mohoDepthFraction = std::clamp(totalCrustThickness / std::max(thermalLidMeters, 1000.0), 0.0, 1.0);
    const double conductiveMohoKelvin =
        surfaceTemperature + mohoDepthFraction * std::max(0.0, mantleTemperature - surfaceTemperature);
    const double radiogenicSelfHeatingKelvin =
        (columnTectonics::bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter * felsicThickness *
         felsicThickness) /
        (2.0 * columnTectonics::continentalCrustThermalConductivityWattsPerMeterKelvin);
    const double mohoTemperatureKelvin =
        std::min(mantleTemperature, conductiveMohoKelvin + radiogenicSelfHeatingKelvin);

    // Sub-Moho mantle elastic core thickness follows the continuous radiogenic geotherm from T_Moho to T_mantle
    // across (H_L - H_crust), collapsing smoothly to 0 in hot thickened radiogenic orogens where T_Moho >= T_e,mantle
    // while reducing identically to max(0, oceanicElasticThickness - H_crust) when radiogenic self-heating is zero.
    const double mantleLidThicknessMeters = std::max(0.0, thermalLidMeters - totalCrustThickness);
    const double subMohoTemperatureSpan = std::max(0.0, mantleTemperature - mohoTemperatureKelvin);
    const double mantleElasticMeters =
        (mohoTemperatureKelvin < mantleElasticIsothermKelvin && subMohoTemperatureSpan > 1.0)
            ? (solidFraction * mantleLidThicknessMeters *
               std::clamp((mantleElasticIsothermKelvin - mohoTemperatureKelvin) / subMohoTemperatureSpan, 0.0, 1.0))
            : 0.0;

    const double mohoCouplingFraction =
        0.5 * (1.0 - std::tanh((mohoTemperatureKelvin - mohoMechanicalDecouplingMidpointKelvin) /
                               mohoMechanicalDecouplingWidthKelvin));
    const double decoupledElasticThickness = std::cbrt(crustElasticMeters * crustElasticMeters * crustElasticMeters +
                                                       mantleElasticMeters * mantleElasticMeters * mantleElasticMeters);
    const double coupledElasticThickness = std::min(oceanicElasticThickness, crustElasticMeters + mantleElasticMeters);
    const double continentalElasticThickness =
        mohoCouplingFraction * coupledElasticThickness + (1.0 - mohoCouplingFraction) * decoupledElasticThickness;

    const double blendedElasticThickness =
        (1.0 - felsicFraction) * oceanicElasticThickness + felsicFraction * continentalElasticThickness;
    return std::clamp(blendedElasticThickness, 0.0, maximumEffectiveElasticThicknessMeters);
}

// Intact thin-plate flexural rigidity D = E * T_e^3 / (12 * (1 - nu^2)) [N*m] (Turcotte & Schubert 2014 Ch. 3).
[[nodiscard]] inline double computeIntactFlexuralRigidityNewtonMeters(double effectiveElasticThicknessMeters) noexcept {
    const double thickness = std::max(effectiveElasticThicknessMeters, 0.0);
    return flexuralRigidityPrefactorPascals * thickness * thickness * thickness;
}

// Damage-softened flexural rigidity realizing free-moment broken-plate flexure at fractured faults & trenches.
[[nodiscard]] inline double computeEffectiveFlexuralRigidityNewtonMeters(double effectiveElasticThicknessMeters,
                                                                         double brittleDamage) noexcept {
    const double intactRigidity = computeIntactFlexuralRigidityNewtonMeters(effectiveElasticThicknessMeters);
    const double intactFraction = std::clamp(1.0 - brittleDamage, 0.0, 1.0);
    const double damageFactor = intactFraction * intactFraction * (1.0 - minimumFlexuralDamageRigidityFactor) +
                                minimumFlexuralDamageRigidityFactor;
    return intactRigidity * damageFactor;
}

// Characteristic flexural length parameter alpha = (4 * D / (rho_m * g))^(1/4) [m] (Turcotte & Schubert 2014 Ch. 3).
[[nodiscard]] inline double computeFlexuralParameterMeters(double flexuralRigidityNewtonMeters,
                                                           double gravityMetersPerSecondSquared) noexcept {
    const double restoringStiffness =
        planetColumns::referenceMantleDensityKilogramsPerCubicMeter * std::max(gravityMetersPerSecondSquared, 1.0e-6);
    if (!(flexuralRigidityNewtonMeters > 0.0)) {
        return 0.0;
    }
    return std::sqrt(std::sqrt((4.0 * flexuralRigidityNewtonMeters) / restoringStiffness));
}

// Smooth viscoelastic Maxwell flexural relaxation timescale tau_flex [s] (Beaumont 1981; Watts 2001 Ch. 6).
[[nodiscard]] inline double computeFlexuralRelaxationTimescaleSeconds(double effectiveElasticThicknessMeters,
                                                                      double surfaceLiquidFraction) noexcept {
    const double solidFraction = 1.0 - columnThermal::smoothMeltMobilityFactor(surfaceLiquidFraction);
    if (!(solidFraction > 1.0e-4) || !(effectiveElasticThicknessMeters > 1.0)) {
        return 0.0;
    }
    const double thicknessRatio = effectiveElasticThicknessMeters / referenceRelaxationElasticThicknessMeters;
    return referenceFlexuralRelaxationTimescaleSeconds * thicknessRatio * solidFraction;
}

} // namespace derivean::simulation::columnFlexure
