#pragma once

#include "column-flexure/constant/ColumnFlexureConstants.hpp"
#include "column-tectonics/constant/ColumnTectonicsConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "planet-columns/fn/ColumnIsostasy.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnFlexure {

// Smooth scale-free planetary surface-hydration factor in [0, 1] distinguishing hydrated Earth-like oceanic lithosphere
// (723.15 K olivine elastic core; Watts 2001) from frozen, arid, or supercritically desiccated planets such as Mars,
// the Moon, and Venus (973.15 K dry olivine/diabase elastic core; Mackwell et al. 1998; Sandwell & Schubert 1992).
// Combines scale-free surface water mass fraction relative to planetary silicate mass (reusing
// columnTectonics::hydrationHalfSaturationWaterMassFraction) with the liquid-water thermal stability window:
// cold freezing ramp [253.15 K, 273.15 K] and supercritical steam cutoff [587.096 K, 647.096 K]. Vacuum Earth
// analytical controls (enableAtmosphere == false) retain the standard hydrated-Earth reference isotherm.
[[nodiscard]] inline double computePlanetarySurfaceHydrationFraction(
    const planetColumns::PlanetColumns& columns, double planetarySurfaceTemperatureKelvin) noexcept {
    if (!columns.parameters.enableAtmosphere) {
        return 1.0;
    }

    const double silicateMassKilograms =
        std::max(1.0, columns.parameters.totalMassKilograms * (1.0 - columns.parameters.ironMassFraction));
    // Match SolvePlateVelocity.hpp accessible water inventory identically (surface oceans + vapor + shallow upper-
    // mantle volatile reserve) so tectonics and flexure share one exact planetary hydration definition.
    const double accessibleWaterMassKilograms = std::max(0.0, columns.atmosphere.condensedSurfaceWaterMassKilograms) +
                                                std::max(0.0, columns.atmosphere.atmosphericWaterVaporMassKilograms) +
                                                0.25 * std::max(0.0, columns.atmosphere.mantleWaterMassKilograms);
    const double accessibleWaterFraction = accessibleWaterMassKilograms / silicateMassKilograms;
    const double waterInventoryFactor =
        accessibleWaterFraction / (accessibleWaterFraction + columnTectonics::hydrationHalfSaturationWaterMassFraction);

    double coldLiquidWaterFactor = 0.0;
    if (planetarySurfaceTemperatureKelvin >= planetaryHydrationFreezingUpperTemperatureKelvin) {
        coldLiquidWaterFactor = 1.0;
    } else if (planetarySurfaceTemperatureKelvin > planetaryHydrationFreezingLowerTemperatureKelvin) {
        const double freezingSpanKelvin =
            planetaryHydrationFreezingUpperTemperatureKelvin - planetaryHydrationFreezingLowerTemperatureKelvin;
        const double normalizedFreezing = std::clamp(
            (planetarySurfaceTemperatureKelvin - planetaryHydrationFreezingLowerTemperatureKelvin) / freezingSpanKelvin,
            0.0, 1.0);
        coldLiquidWaterFactor = normalizedFreezing * normalizedFreezing * (3.0 - 2.0 * normalizedFreezing);
    }

    double subcriticalLiquidWaterFactor = 1.0;
    if (planetarySurfaceTemperatureKelvin >= planetaryHydrationSupercriticalUpperTemperatureKelvin) {
        subcriticalLiquidWaterFactor = 0.0;
    } else if (planetarySurfaceTemperatureKelvin > planetaryHydrationSupercriticalLowerTemperatureKelvin) {
        const double supercriticalSpanKelvin = planetaryHydrationSupercriticalUpperTemperatureKelvin -
                                               planetaryHydrationSupercriticalLowerTemperatureKelvin;
        const double normalizedSupercritical =
            std::clamp((planetarySurfaceTemperatureKelvin - planetaryHydrationSupercriticalLowerTemperatureKelvin) /
                           supercriticalSpanKelvin,
                       0.0, 1.0);
        subcriticalLiquidWaterFactor =
            1.0 - normalizedSupercritical * normalizedSupercritical * (3.0 - 2.0 * normalizedSupercritical);
    }

    return waterInventoryFactor * coldLiquidWaterFactor * subcriticalLiquidWaterFactor;
}

// Computes effective elastic thickness T_e [m] of oceanic and continental lithosphere (Watts 2001; Burov & Diament
// 1995, JGR 100(B3), 3905-3927; Mackwell et al. 1998; Sandwell & Schubert 1992):
//  - Hydrated oceanic lithosphere tracks the 450 C (723.15 K) olivine elastic-core isotherm (~3 km at ridges, ~30-35
//    km old); frozen, arid, or supercritical planets smoothly shift to the 700 C (973.15 K) anhydrous olivine/diabase
//    core. When planetaryMeanSurfaceTemperatureKelvin > 0, hydrothermal hydration is gated by the global planetary
//    mean surface temperature to avoid local single-column T_e inversions on wet ocean worlds; otherwise standalone
//    single-column calls fall back to columns.surfaceTemperatureKelvin[columnIndex].
//  - Continental lithosphere couples/decouples upper-crust quartz elastic layer (623 K BDT via ColumnIsostasy.hpp) and
//    sub-Moho mantle elastic core smoothly across Dirichlet radiogenic Moho temperature via Burov & Diament (1995)
//    Eq. 9:
//      T_e,decoupled = (h_c^3 + h_m^3)^(1/3)   (hot orogens / rifts -> ~12-20 km)
//      T_e,coupled   = h_c + h_m               (cold cratonic shields -> ~45-80 km)
[[nodiscard]] inline double computeEffectiveElasticThicknessMeters(
    const planetColumns::PlanetColumns& columns, std::uint32_t columnIndex,
    double planetaryMeanSurfaceTemperatureKelvin = -1.0) noexcept {
    const double liquidFraction = columns.surfaceLiquidFraction[columnIndex];
    const double solidFraction = 1.0 - columnThermal::smoothMeltMobilityFactor(liquidFraction);
    if (!(solidFraction > 1.0e-4)) {
        return 0.0;
    }

    const double surfaceTemperature = columns.surfaceTemperatureKelvin[columnIndex];
    const double mantleTemperature = columns.mantleTemperatureKelvin[columnIndex];
    const double hydrationTemperatureKelvin =
        planetaryMeanSurfaceTemperatureKelvin > 0.0 ? planetaryMeanSurfaceTemperatureKelvin : surfaceTemperature;
    const double surfaceHydrationFraction =
        computePlanetarySurfaceHydrationFraction(columns, hydrationTemperatureKelvin);
    const double dryPlanetaryFraction = 1.0 - surfaceHydrationFraction;
    const double oceanicBaseElasticIsothermKelvin =
        oceanicElasticIsothermKelvin + dryPlanetaryLithosphereElasticIsothermBoostKelvin * dryPlanetaryFraction;

    const double keelThicknessMeters = columns.cratonicKeelThicknessMeters[columnIndex];
    const double cratonicDehydrationFraction =
        keelThicknessMeters / (keelThicknessMeters + columnTectonics::cratonicKeelStiffeningScaleMeters);
    const double mantleElasticIsothermKelvin = std::max(
        oceanicBaseElasticIsothermKelvin,
        oceanicElasticIsothermKelvin + dryCratonicKeelElasticIsothermBoostKelvin * cratonicDehydrationFraction);

    if (surfaceTemperature >= mantleElasticIsothermKelvin || mantleTemperature <= surfaceTemperature + 1.0) {
        return 0.0;
    }

    // Pure oceanic end-member uses strictly the oceanic thermal lithosphere H_L (without cratonic keel) so thickened
    // hot continental orogens sitting on basal mafic crust are never polluted by a phantom oceanic-keel thickness.
    const double pureOceanicLidMeters = std::max(columns.lithosphereThicknessMeters[columnIndex], 0.0);
    const double oceanicOlivineFraction = std::clamp(
        (oceanicBaseElasticIsothermKelvin - surfaceTemperature) / (mantleTemperature - surfaceTemperature), 0.0, 1.0);
    const double pureOceanicElasticThickness = solidFraction * pureOceanicLidMeters * oceanicOlivineFraction;

    const double felsicThickness = columns.felsicThicknessMeters[columnIndex];
    if (!(felsicThickness > 0.0)) {
        return std::clamp(pureOceanicElasticThickness, 0.0, maximumEffectiveElasticThicknessMeters);
    }

    // Full Jordan (1978) cratonic tectosphere thermal depth H_L + H_keel (~180-260 km Archean shields) yields Jaupart
    // & Mareschal (2003) cratonic Moho temperatures (~350-450 C) and Burov & Diament (1995) shield elastic thicknesses
    // (50-80 km) while hot thickened 55+ km orogens decouple via steady-state Dirichlet radiogenic Moho heating.
    const double thermalLidMeters = std::max(pureOceanicLidMeters + keelThicknessMeters, 0.0);
    const double mantleOlivineFraction = std::clamp(
        (mantleElasticIsothermKelvin - surfaceTemperature) / (mantleTemperature - surfaceTemperature), 0.0, 1.0);
    const double fullThermalLidElasticCap = solidFraction * thermalLidMeters * mantleOlivineFraction;

    const double basaltThickness = columns.basaltThicknessMeters[columnIndex];
    const double totalCrustThickness = basaltThickness + felsicThickness;

    const auto brittleSupport = planetColumns::computeContinentalBrittleSupport(columns, columnIndex);
    const double crustElasticMeters = solidFraction * brittleSupport.brittleCrustThicknessMeters;

    const double clampedThermalLidMeters = std::max(thermalLidMeters, 1000.0);
    const double mohoDepthFraction = std::clamp(totalCrustThickness / clampedThermalLidMeters, 0.0, 1.0);
    const double conductiveMohoKelvin =
        surfaceTemperature + mohoDepthFraction * std::max(0.0, mantleTemperature - surfaceTemperature);
    const double radiogenicSelfHeatingKelvin =
        ((columnTectonics::bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter * felsicThickness *
          felsicThickness) /
         (2.0 * thermodynamics::felsicEquationOfState.thermalConductivityWattsPerMeterKelvin)) *
        (1.0 - mohoDepthFraction);
    const double mohoTemperatureKelvin =
        std::min(mantleTemperature, conductiveMohoKelvin + radiogenicSelfHeatingKelvin);

    // Sub-Moho mantle elastic core thickness follows the continuous radiogenic geotherm from T_Moho to T_mantle
    // across (H_L + H_keel - H_crust), collapsing smoothly to 0 in hot thickened radiogenic orogens where
    // T_Moho >= T_e,mantle while reducing identically to max(0, fullThermalLidElasticCap - H_crust) when radiogenic
    // self-heating is zero.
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
    const double coupledElasticThickness = std::min(fullThermalLidElasticCap, crustElasticMeters + mantleElasticMeters);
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
