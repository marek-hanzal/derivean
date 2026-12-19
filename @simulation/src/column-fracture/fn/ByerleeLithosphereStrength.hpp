#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnFracture {

// C-infinity smooth brittle elastic layer thickness from linear conductive lithospheric geotherm down to the
// brittle-ductile transition isotherm T_BDT = 873 K (Kohlstedt, Evans & Mackwell 1995; Turcotte & Schubert 2014),
// weighted continuously by solid fraction (1 - smoothMeltMobilityFactor(phi)) with zero jump at phi == 0.40.
[[nodiscard]] inline double computeBrittleLithosphereThicknessMeters(double lithosphereThicknessMeters,
                                                                     double surfaceTemperatureKelvin,
                                                                     double mantleTemperatureKelvin,
                                                                     double surfaceLiquidFraction) noexcept {
    if (!(lithosphereThicknessMeters > 0.0) || surfaceTemperatureKelvin >= brittleDuctileTransitionTemperatureKelvin) {
        return 0.0;
    }
    const double solidFraction = 1.0 - columnThermal::smoothMeltMobilityFactor(surfaceLiquidFraction);
    const double temperatureSpan = std::max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const double brittleFraction =
        std::clamp((brittleDuctileTransitionTemperatureKelvin - surfaceTemperatureKelvin) / temperatureSpan, 0.0, 1.0);
    return solidFraction * lithosphereThicknessMeters * brittleFraction;
}

// Exact depth-integrated thermoelastic cooling strain capacity of a conductive brittle layer [0, H_b] [m]:
//   M_th = integral_0^{H_b} alpha_L * (T_BDT - T(z)) dz = 0.5 * alpha_L * max(0, T_BDT - T_surf) * H_b
// Under the linear conductive geotherm T(z) = T_surf + (T_BDT - T_surf) * (z / H_b), exact mean cooling is
// 0.5 * (T_BDT - T_surf) (~310 K), completely eliminating shallow-crust node bias and molten-threshold jumps.
[[nodiscard]] inline double computeBrittleThermalStrainIntegralMeters(double brittleThicknessMeters,
                                                                      double surfaceTemperatureKelvin) noexcept {
    const double coolingSpanKelvin =
        std::max(0.0, brittleDuctileTransitionTemperatureKelvin - surfaceTemperatureKelvin);
    return 0.5 * linearThermalExpansionPerKelvin * coolingSpanKelvin * std::max(brittleThicknessMeters, 0.0);
}

// Representative lower-brittle-lid temperature for viscoelastic relaxation and damage annealing, smoothly blended from
// mean brittle temperature 0.5 * (T_surf + min(T_m, T_BDT)) toward T_m when molten.
[[nodiscard]] inline double computeBrittleRelaxationTemperatureKelvin(double surfaceTemperatureKelvin,
                                                                      double mantleTemperatureKelvin,
                                                                      double surfaceLiquidFraction) noexcept {
    const double mobility = columnThermal::smoothMeltMobilityFactor(surfaceLiquidFraction);
    const double solidMeanTemperature =
        0.5 * (surfaceTemperatureKelvin + std::min(mantleTemperatureKelvin, brittleDuctileTransitionTemperatureKelvin));
    return (1.0 - mobility) * solidMeanTemperature + mobility * mantleTemperatureKelvin;
}

// Depth-averaged layered Anderson (1905) + Byerlee (1978) extensional (normal-faulting) yield strength [Pa]
// integrating exact overburden across basalt/felsic crust and underlying mantle peridotite inside [0, H_b].
[[nodiscard]] inline double computeLayeredByerleeNormalFaultStrengthPascals(
    double brittleThicknessMeters, double crustThicknessMeters, double crustDensityKilogramsPerCubicMeter,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double friction = rockInternalFrictionCoefficient;
    const double inverseHypotenuse = 1.0 / std::sqrt(1.0 + friction * friction);
    const double sineFriction = friction * inverseHypotenuse;
    const double cosineFriction = inverseHypotenuse;
    const double cohesionInterceptPascals = (2.0 * intactRockCohesionPascals * cosineFriction) / (1.0 + sineFriction);
    const double normalFaultFactor = (2.0 * sineFriction) / (1.0 + sineFriction);

    const double clampedBrittle = std::max(brittleThicknessMeters, 0.0);
    if (!(clampedBrittle > 0.0)) {
        return cohesionInterceptPascals;
    }
    const double crustInBrittle = std::min(std::max(crustThicknessMeters, 0.0), clampedBrittle);
    const double mantleInBrittle = clampedBrittle - crustInBrittle;
    const double gravity = std::max(surfaceGravityMetersPerSecondSquared, 0.0);
    const double pressureAtCrustBase = crustDensityKilogramsPerCubicMeter * gravity * crustInBrittle;
    const double integralCrustPressure = 0.5 * pressureAtCrustBase * crustInBrittle;
    const double integralMantlePressure =
        pressureAtCrustBase * mantleInBrittle +
        0.5 * planetColumns::referenceMantleDensityKilogramsPerCubicMeter * gravity * mantleInBrittle * mantleInBrittle;
    const double meanOverburdenPascals = (integralCrustPressure + integralMantlePressure) / clampedBrittle;
    return cohesionInterceptPascals + normalFaultFactor * meanOverburdenPascals;
}

// Maxwell (1867) viscoelastic stress-relaxation timescale tau_M = eta_crust(T) / G from credited dry diabase creep
// (Mackwell, Zimmerman & Kohlstedt 1998: Q = 485 kJ/mol, eta_ref = 2e20 Pa*s at 1400 K).
[[nodiscard]] inline double computeMaxwellRelaxationSeconds(double temperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::basaltEquationOfState.solidActivationEnergyJoulesPerMole;
    constexpr double referenceViscosity = thermodynamics::basaltEquationOfState.solidReferenceViscosityPascalSeconds;
    constexpr double referenceTemperature = thermodynamics::basaltEquationOfState.solidReferenceTemperatureKelvin;
    constexpr double shearModulusPascals = 0.375 * lithosphereYoungModulusPascals;

    const double clampedTemperature = std::max(temperatureKelvin, 300.0);
    const double exponent = std::clamp(
        (activationEnergy / gasConstant) * ((1.0 / clampedTemperature) - (1.0 / referenceTemperature)), -20.0, 40.0);
    return (referenceViscosity * std::exp(exponent)) / shearModulusPascals;
}

// Exact exponential-integrator factor phi_1(x) = (1 - exp(-x)) / x for dt-independent Maxwell viscoelastic integration
// of d(epsilon)/dt + epsilon / tau_M = rate. Eliminates operator-splitting error for all dt / tau_M in [0, inf).
[[nodiscard]] inline double evaluateExponentialIntegratorPhiOne(double dimensionlessStep) noexcept {
    if (!(dimensionlessStep > 0.0)) {
        return 1.0;
    }
    if (dimensionlessStep < 1.0e-7) {
        return 1.0 - 0.5 * dimensionlessStep;
    }
    return -std::expm1(-dimensionlessStep) / dimensionlessStep;
}

// Thermally activated lithospheric fault annealing with Zener grain-growth pinning Z(D) = (1 - 0.9 D^3)^2
// (Bercovici & Ricard 2012, 2014; reconciled with docs/credits.md: 35 Myr at 940 K, E_h = 180 kJ/mol).
[[nodiscard]] inline double computeDamageHealingTimescaleSeconds(double temperatureKelvin,
                                                                 double currentDamage) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    const double clampedTemperature = std::max(temperatureKelvin, 300.0);
    const double exponent =
        std::clamp((damageHealingActivationEnergyJoulesPerMole / gasConstant) *
                       ((1.0 / clampedTemperature) - (1.0 / referenceDamageHealingTemperatureKelvin)),
                   -15.0, 35.0);
    const double clampedDamage = std::clamp(currentDamage, 0.0, 1.0);
    const double pinningFactor = 1.0 - zenerPinningCoefficient * clampedDamage * clampedDamage * clampedDamage;
    const double zenerSlowdown = 1.0 / std::max(pinningFactor * pinningFactor, 1.0e-4);
    return referenceDamageHealingTimescaleSeconds * std::exp(exponent) * zenerSlowdown;
}

// Quadratic Francfort-Marigo stiffness factor s(D) = (1 - D)^2 * (1 - s_min) + s_min (Bourdin et al. 2008).
[[nodiscard]] inline double computeDegradedStiffnessFactor(double damage) noexcept {
    const double intactFraction = std::clamp(1.0 - damage, 0.0, 1.0);
    return intactFraction * intactFraction * (1.0 - residualFracturedStiffnessFraction) +
           residualFracturedStiffnessFraction;
}

} // namespace derivean::simulation::columnFracture
