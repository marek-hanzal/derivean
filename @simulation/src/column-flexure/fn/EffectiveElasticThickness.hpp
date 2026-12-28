#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "math/fn/Smoothstep.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "planet-columns/fn/ColumnGeotherm.hpp"
#include "planet-columns/fn/ColumnHydration.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/fn/ColumnLithosphereGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "rheology/fn/MeltMobility.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnFlexure {

// Thin forwarding wrapper to the canonical planetary surface-hydration law in ColumnHydration.hpp.
[[nodiscard]] inline double computePlanetarySurfaceHydrationFraction(
    const planetColumns::PlanetColumns& columns, double planetarySurfaceTemperatureKelvin,
    double precomputedSpatialSurfaceWaterMassKilograms = -1.0) noexcept {
    return planetColumns::computePlanetarySurfaceHydrationFraction(columns, planetarySurfaceTemperatureKelvin,
                                                                   precomputedSpatialSurfaceWaterMassKilograms);
}

// Computes effective elastic thickness T_e [m] of oceanic and continental lithosphere (Watts 2001; Burov & Diament
// 1995, JGR 100(B3), 3905-3927; Mackwell et al. 1998; Sandwell & Schubert 1992):
//  - Hydrated oceanic lithosphere tracks the 450 C (723.15 K) olivine elastic-core isotherm (~3 km at ridges, ~30-35
//    km old); frozen, arid, or supercritical planets smoothly shift to the 700 C (973.15 K) anhydrous olivine/diabase
//    core. When planetaryMeanSurfaceTemperatureKelvin > 0, hydrothermal hydration is gated by the global planetary
//    mean surface temperature to avoid local single-column T_e inversions on wet ocean worlds; otherwise standalone
//    single-column calls fall back to columns.surfaceTemperatureKelvin[columnIndex].
//  - Continental lithosphere uses the unified total thermal lithosphere depth H_L (ColumnLithosphereGeometry.hpp; no
//    H_L + H_keel stacking) and couples/decouples upper-crust quartz elastic layer (623 K BDT via ColumnIsostasy.hpp),
//    cold lower crust [h_c, H_crust], and sub-Moho mantle elastic core smoothly across Dirichlet radiogenic Moho
//    temperature via Burov & Diament (1995) Eq. 9:
//      T_e,decoupled = (h_c^3 + h_m^3)^(1/3)         (hot orogens / rifts -> ~12-20 km)
//      T_e,coupled   = min(H_cap, H_crust + h_m)     (cold cratonic shields -> ~50-80 km monolithic beam)
[[nodiscard]] inline double computeEffectiveElasticThicknessMeters(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double planetaryMeanSurfaceTemperatureKelvin = -1.0, double precomputedSpatialSurfaceWaterMassKilograms = -1.0,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds) noexcept {
    const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
    const double solidFraction = 1.0 - rheology::smoothMeltMobilityFactor(liquidFraction);
    if (!(solidFraction > 1.0e-4)) {
        return 0.0;
    }

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double hydrationTemperatureKelvin =
        planetaryMeanSurfaceTemperatureKelvin > 0.0 ? planetaryMeanSurfaceTemperatureKelvin : surfaceTemperature;
    const double surfaceHydrationFraction = planetColumns::computePlanetarySurfaceHydrationFraction(
        columns, hydrationTemperatureKelvin, precomputedSpatialSurfaceWaterMassKilograms);
    const double dryPlanetaryFraction = 1.0 - surfaceHydrationFraction;
    const double oceanicBaseElasticIsothermKelvin =
        oceanicElasticIsothermKelvin + dryPlanetaryLithosphereElasticIsothermBoostKelvin * dryPlanetaryFraction;

    const auto lithosphereGeometry = planetColumns::computeColumnLithosphereGeometry(columns, columnIndex);
    const double effectiveKeelThicknessMeters = lithosphereGeometry.effectiveSubMohoKeelThicknessMeters;
    const double cratonicDehydrationFraction =
        effectiveKeelThicknessMeters /
        (effectiveKeelThicknessMeters + planetColumns::cratonicKeelStiffeningScaleMeters);
    const double mantleElasticIsothermKelvin = std::max(
        oceanicBaseElasticIsothermKelvin,
        oceanicElasticIsothermKelvin + dryCratonicKeelElasticIsothermBoostKelvin * cratonicDehydrationFraction);

    if (surfaceTemperature >= mantleElasticIsothermKelvin || mantleTemperature <= surfaceTemperature + 1.0) {
        return 0.0;
    }

    const double thermalLidMeters = lithosphereGeometry.thermalLithosphereThicknessMeters;
    const double oceanicOlivineFraction = std::clamp(
        (oceanicBaseElasticIsothermKelvin - surfaceTemperature) / (mantleTemperature - surfaceTemperature), 0.0, 1.0);
    const double pureOceanicElasticThickness = solidFraction * thermalLidMeters * oceanicOlivineFraction;

    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(felsicThickness > 0.0)) {
        return std::clamp(pureOceanicElasticThickness, 0.0, maximumEffectiveElasticThicknessMeters);
    }

    const double mantleOlivineFraction = std::clamp(
        (mantleElasticIsothermKelvin - surfaceTemperature) / (mantleTemperature - surfaceTemperature), 0.0, 1.0);
    const double fullThermalLidElasticCap = solidFraction * thermalLidMeters * mantleOlivineFraction;

    const double totalCrustThickness = lithosphereGeometry.totalCrustThicknessMeters;

    const auto brittleSupport =
        planetColumns::computeContinentalBrittleSupport(columns, columnIndex, elapsedSeconds, surfaceHydrationFraction);
    const double crustElasticMeters = solidFraction * brittleSupport.brittleCrustThicknessMeters;

    const double crustalThermalResistance =
        columnIndex < columns.crustalThermalResistanceSquareMeterKelvinPerWatt.size()
            ? columns.crustalThermalResistanceSquareMeterKelvinPerWatt[columnIndex]
            : 0.0;
    const double mohoTemperatureKelvin = planetColumns::computeColumnMohoTemperatureKelvin(
        surfaceTemperature, mantleTemperature, felsicThickness, totalCrustThickness, thermalLidMeters, elapsedSeconds,
        crustalThermalResistance, columns.basaltThicknessMeters[columnIndex]);

    // Sub-Moho mantle elastic core thickness follows the continuous radiogenic geotherm from T_Moho to T_mantle
    // across (H_L - H_crust), collapsing smoothly to 0 in hot thickened radiogenic orogens where T_Moho >= T_e,mantle
    // while reducing identically to max(0, fullThermalLidElasticCap - H_crust) when radiogenic self-heating is zero.
    const double mantleLidThicknessMeters = lithosphereGeometry.subMohoMantleLidThicknessMeters;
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
    // Burov & Diament (1995) Eq. 9 coupled monolithic plate includes the cold mechanically competent lower crust
    // [h_c, H_crust] bridging the upper crust and sub-Moho mantle elastic core, bounded continuously by
    // fullThermalLidElasticCap.
    const double coupledCrustThicknessMeters =
        std::max(crustElasticMeters, solidFraction * std::min(totalCrustThickness, thermalLidMeters));
    const double coupledElasticThickness =
        std::min(fullThermalLidElasticCap, coupledCrustThicknessMeters + mantleElasticMeters);
    const double continentalElasticThickness =
        mohoCouplingFraction * coupledElasticThickness + (1.0 - mohoCouplingFraction) * decoupledElasticThickness;

    const double normalizedFelsicBlend = std::clamp(felsicThickness / continentalFlexureBlendThicknessMeters, 0.0, 1.0);
    const double continentalBlendFraction =
        normalizedFelsicBlend * normalizedFelsicBlend * (3.0 - 2.0 * normalizedFelsicBlend);
    const double blendedElasticThickness = (1.0 - continentalBlendFraction) * pureOceanicElasticThickness +
                                           continentalBlendFraction * continentalElasticThickness;
    return std::clamp(blendedElasticThickness, 0.0, maximumEffectiveElasticThicknessMeters);
}

// Intact thin-plate flexural rigidity D = E * T_e^3 / (12 * (1 - nu^2)) [N*m] (Turcotte & Schubert 2014 Ch. 3).
[[nodiscard]] inline double computeIntactFlexuralRigidityNewtonMeters(double effectiveElasticThicknessMeters) noexcept {
    const double thickness = std::max(effectiveElasticThicknessMeters, 0.0);
    return flexuralRigidityPrefactorPascals * thickness * thickness * thickness;
}

// Damage stiffness degradation factor shared by thin-plate bending rigidity and spherical-shell membrane restoring
// stiffness across fractured faults and subduction trenches.
[[nodiscard]] inline double computeFlexuralDamageStiffnessFactor(double brittleDamage) noexcept {
    const double intactFraction = std::clamp(1.0 - brittleDamage, 0.0, 1.0);
    return intactFraction * intactFraction * (1.0 - minimumFlexuralDamageRigidityFactor) +
           minimumFlexuralDamageRigidityFactor;
}

// Damage-softened flexural rigidity realizing free-moment broken-plate flexure at fractured faults & trenches.
[[nodiscard]] inline double computeEffectiveFlexuralRigidityNewtonMeters(double effectiveElasticThicknessMeters,
                                                                         double brittleDamage) noexcept {
    const double intactRigidity = computeIntactFlexuralRigidityNewtonMeters(effectiveElasticThicknessMeters);
    return intactRigidity * computeFlexuralDamageStiffnessFactor(brittleDamage);
}

// Damage-consistent local shallow-shell (l >> 1) diagonal approximation k_mem = E_eff * T_e / R^2 [N/m^3] to the
// spherical-shell membrane restoring stiffness of Turcotte, Willemann, Haxby & Norberry (1981) Eq. 11
// (docs/credits.md), preserving variational SPD structure under spatially variable D(x), T_e(x). Validity range for
// Poisson ratio nu = 1/3: <= 7% membrane stiffness error for spherical-harmonic degrees l >= 4, +33% overestimate at
// l = 2, and non-vanishing at l = 1 (rigid translation mode). Contributes ~0.2% of mantle buoyancy on Earth and ~25%
// on Moon-sized rigid planetary shells while releasing hoop stress across fractured plate boundaries.
[[nodiscard]] inline double computeSphericalMembraneStiffnessNewtonsPerCubicMeter(
    double effectiveElasticThicknessMeters, double brittleDamage, double planetRadiusMeters) noexcept {
    const double thickness = std::max(effectiveElasticThicknessMeters, 0.0);
    if (!(thickness > 0.0) || !(planetRadiusMeters > 0.0)) {
        return 0.0;
    }
    const double effectiveYoungModulus =
        flexureYoungModulusPascals * computeFlexuralDamageStiffnessFactor(brittleDamage);
    return (effectiveYoungModulus * thickness) / (planetRadiusMeters * planetRadiusMeters);
}

// Submarine vs subaerial hydrostatic restoring stiffness k_sub = (rho_m - f_sub * rho_w) * g [N/m^3] (Watts 2001
// Ch. 3 Eq. 3.12; docs/credits.md), smoothly transitioning from dry rho_m * g to submerged (rho_m - rho_w) * g as
// ocean water fills flexed troughs and trenches.
[[nodiscard]] inline double computeSubmarineFoundationStiffnessNewtonsPerCubicMeter(
    double waterDepthMeters, double gravityMetersPerSecondSquared) noexcept {
    const double submergenceFraction =
        math::evaluateSmoothStep(0.0, submarineFlexureTransitionDepthMeters, std::max(waterDepthMeters, 0.0));
    const double effectiveDensityContrast =
        planetColumns::referenceMantleDensityKilogramsPerCubicMeter -
        submergenceFraction * planetColumns::referenceWaterDensityKilogramsPerCubicMeter;
    return effectiveDensityContrast * std::max(gravityMetersPerSecondSquared, 1.0e-6);
}

// Characteristic flexural length parameter alpha = (4 * D / k_sub)^(1/4) [m] (Turcotte & Schubert 2014 Ch. 3;
// Watts 2001 Ch. 3 Eq. 3.12), using submarine restoring stiffness (rho_m - rho_w) * g when submerged.
[[nodiscard]] inline double computeFlexuralParameterMeters(double flexuralRigidityNewtonMeters,
                                                           double gravityMetersPerSecondSquared,
                                                           double waterDepthMeters = 0.0) noexcept {
    const double restoringStiffness =
        computeSubmarineFoundationStiffnessNewtonsPerCubicMeter(waterDepthMeters, gravityMetersPerSecondSquared);
    if (!(flexuralRigidityNewtonMeters > 0.0)) {
        return 0.0;
    }
    return std::sqrt(std::sqrt((4.0 * flexuralRigidityNewtonMeters) / restoringStiffness));
}

// Smooth viscoelastic Maxwell flexural relaxation timescale tau_flex [s] (Beaumont 1981; Watts 2001 Ch. 6).
[[nodiscard]] inline double computeFlexuralRelaxationTimescaleSeconds(double effectiveElasticThicknessMeters,
                                                                      double surfaceLiquidFraction) noexcept {
    const double solidFraction = 1.0 - rheology::smoothMeltMobilityFactor(surfaceLiquidFraction);
    if (!(solidFraction > 1.0e-4) || !(effectiveElasticThicknessMeters > 1.0)) {
        return 0.0;
    }
    const double thicknessRatio = effectiveElasticThicknessMeters / referenceRelaxationElasticThicknessMeters;
    return referenceFlexuralRelaxationTimescaleSeconds * thicknessRatio * solidFraction;
}

} // namespace derivean::simulation::columnFlexure
