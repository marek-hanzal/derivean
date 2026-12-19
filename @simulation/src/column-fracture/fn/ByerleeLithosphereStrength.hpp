#pragma once

#include "column-fracture/constant/ColumnFractureConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::simulation::columnFracture {

// Effective brittle elastic layer thickness from linear conductive lithospheric geotherm down to the
// brittle-ductile transition isotherm T_BDT = 873 K (Kohlstedt, Evans & Mackwell 1995; Turcotte & Schubert 2014).
[[nodiscard]] inline double computeBrittleLithosphereThicknessMeters(double lithosphereThicknessMeters,
                                                                     double surfaceTemperatureKelvin,
                                                                     double mantleTemperatureKelvin,
                                                                     double surfaceLiquidFraction) noexcept {
    if (surfaceLiquidFraction > planetColumns::crustMeltPercolationThreshold || !(lithosphereThicknessMeters > 0.0) ||
        surfaceTemperatureKelvin >= brittleDuctileTransitionTemperatureKelvin) {
        return 0.0;
    }
    const double temperatureSpan = std::max(mantleTemperatureKelvin - surfaceTemperatureKelvin, 1.0);
    const double brittleFraction =
        std::clamp((brittleDuctileTransitionTemperatureKelvin - surfaceTemperatureKelvin) / temperatureSpan, 0.0, 1.0);
    return lithosphereThicknessMeters * brittleFraction;
}

// Effective representative temperature of the load-bearing upper brittle lithosphere (clamped at T_BDT).
[[nodiscard]] inline double computeEffectiveBrittleTemperatureKelvin(double surfaceTemperatureKelvin,
                                                                     double crustTemperatureKelvin,
                                                                     double surfaceLiquidFraction) noexcept {
    if (surfaceLiquidFraction > planetColumns::crustMeltPercolationThreshold) {
        return brittleDuctileTransitionTemperatureKelvin;
    }
    const double meanUpperTemperature = 0.5 * (surfaceTemperatureKelvin + crustTemperatureKelvin);
    return std::min(meanUpperTemperature, brittleDuctileTransitionTemperatureKelvin);
}

// Depth-averaged Anderson (1905) + Byerlee (1978) extensional (normal-faulting) differential yield strength [Pa]
// across a brittle layer of thickness H_b:
//   sin(phi) = mu / sqrt(1 + mu^2),  cos(phi) = 1 / sqrt(1 + mu^2)
//   sigma_y(z) = (2 * C_0 * cos(phi) + 2 * rho * g * z * sin(phi)) / (1 + sin(phi))
//   mean sigma_y = sigma_c + 0.5 * (d sigma_y / dz) * H_b
[[nodiscard]] inline double computeByerleeNormalFaultStrengthPascals(
    double brittleThicknessMeters, double rockDensityKilogramsPerCubicMeter,
    double surfaceGravityMetersPerSecondSquared) noexcept {
    const double friction = rockInternalFrictionCoefficient;
    const double inverseHypotenuse = 1.0 / std::sqrt(1.0 + friction * friction);
    const double sineFriction = friction * inverseHypotenuse;
    const double cosineFriction = inverseHypotenuse;
    const double cohesionInterceptPascals = (2.0 * intactRockCohesionPascals * cosineFriction) / (1.0 + sineFriction);
    const double depthGradientPascalsPerMeter = (2.0 * sineFriction / (1.0 + sineFriction)) *
                                                rockDensityKilogramsPerCubicMeter *
                                                surfaceGravityMetersPerSecondSquared;
    return cohesionInterceptPascals + 0.5 * depthGradientPascalsPerMeter * std::max(brittleThicknessMeters, 0.0);
}

// Maxwell viscoelastic stress-relaxation timescale tau_M = eta_crust(T) / G from credited dry diabase creep
// (Mackwell, Zimmerman & Kohlstedt 1998: Q = 485 kJ/mol, eta_ref = 2e20 Pa*s at 1400 K).
[[nodiscard]] inline double computeMaxwellRelaxationSeconds(double temperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::basaltEquationOfState.solidActivationEnergyJoulesPerMole;
    constexpr double referenceViscosity = thermodynamics::basaltEquationOfState.solidReferenceViscosityPascalSeconds;
    constexpr double referenceTemperature = thermodynamics::basaltEquationOfState.solidReferenceTemperatureKelvin;
    // Shear modulus G = 3/8 * E for Poisson ratio nu = 1/3.
    constexpr double shearModulusPascals = 0.375 * lithosphereYoungModulusPascals;

    const double clampedTemperature = std::max(temperatureKelvin, 300.0);
    const double exponent = std::clamp(
        (activationEnergy / gasConstant) * ((1.0 / clampedTemperature) - (1.0 / referenceTemperature)), -20.0, 40.0);
    const double viscosityPascalSeconds = referenceViscosity * std::exp(exponent);
    return viscosityPascalSeconds / shearModulusPascals;
}

// Thermally activated lithospheric fault annealing timescale (Bercovici & Ricard 2012, 2014):
// rapid healing above 900 K, long-lived geological memory (>1 Gyr) in cold lithosphere (<550 K).
[[nodiscard]] inline double computeDamageHealingTimescaleSeconds(double temperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double healingActivationEnergyJoulesPerMole = 2.0e5; // grain-growth activation ~200 kJ/mol
    const double clampedTemperature = std::max(temperatureKelvin, 300.0);
    const double exponent =
        std::clamp((healingActivationEnergyJoulesPerMole / gasConstant) *
                       ((1.0 / clampedTemperature) - (1.0 / referenceDamageHealingTemperatureKelvin)),
                   -15.0, 35.0);
    return referenceDamageHealingTimescaleSeconds * std::exp(exponent);
}

// Quadratic Francfort-Marigo stiffness factor s(D) = (1 - D)^2 + s_min.
[[nodiscard]] inline double computeDegradedStiffnessFactor(double damage) noexcept {
    const double intactFraction = std::clamp(1.0 - damage, 0.0, 1.0);
    return intactFraction * intactFraction * (1.0 - residualFracturedStiffnessFraction) +
           residualFracturedStiffnessFraction;
}

} // namespace derivean::simulation::columnFracture
