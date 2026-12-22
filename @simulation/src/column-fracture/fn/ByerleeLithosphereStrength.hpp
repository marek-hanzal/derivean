#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "column-thermal/fn/ColumnThermalSolver.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"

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

// Thermally activated lithospheric fault annealing with Zener grain-growth pinning Z(D) = (1 - 0.50 D^3)^2
// (Bercovici & Ricard 2012, 2014; reconciled with docs/credits.md: 18 Myr at 940 K, E_h = 180 kJ/mol).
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
