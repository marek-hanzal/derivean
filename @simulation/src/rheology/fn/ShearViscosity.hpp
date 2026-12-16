#pragma once

#include "rheology/schema/ShearViscosityInputs.hpp"
#include "thermodynamics/schema/MaterialEquationOfState.hpp"

namespace derivean::simulation::rheology {

// Smooth Costa, Caricchi & Bagdassarov (2009) error-function rheological transition in [0, 1]
// mapping liquid fraction across the crystal-suspension percolation threshold.
[[nodiscard]] double computeSmoothFluidMobilityFactor(double liquidFraction, double percolationThreshold) noexcept;

// Exact analytic derivative d(fluidMobility)/d(liquidFraction) >= 0 of computeSmoothFluidMobilityFactor.
[[nodiscard]] double computeSmoothFluidMobilityDerivative(double liquidFraction, double percolationThreshold) noexcept;

// Smooth bounded Arrhenius temperature scaling eta(T) = eta_ref * exp(clamp(B * (T_ref / T - 1), minExp, maxExp)).
[[nodiscard]] double computeArrheniusScaledViscosityPascalSeconds(double referenceViscosityPascalSeconds,
                                                                  double temperatureKelvin,
                                                                  double referenceTemperatureKelvin,
                                                                  double activationRatio, double minimumExponent,
                                                                  double maximumExponent) noexcept;

// Pressure- and temperature-dependent Karato & Wu (1993) solid-state diffusion/dislocation creep viscosity:
//   eta_solid(T, P) = eta_0 * exp((E* + P * V*) / (R * T) - (E* + P_ref * V*) / (R * T_ref)).
[[nodiscard]] double computePressureTemperatureCreepViscosityPascalSeconds(
    double referenceViscosityPascalSeconds, double pressurePascals, double temperatureKelvin,
    double activationEnergyJoulesPerMole, double activationVolumeCubicMetersPerMole, double referenceTemperatureKelvin,
    double referencePressurePascals) noexcept;

// Evaluates pure solid-state creep viscosity [Pa*s] directly from MaterialEquationOfState at (pressure, temperature).
[[nodiscard]] double computeSolidCreepViscosityFromEquationOfState(
    const thermodynamics::MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin) noexcept;

// Evaluates data-driven effective shear viscosity [Pa*s] combining Karato & Wu (1993) pressure-temperature solid creep
// with the Costa et al. (2009) log-space crystal-fraction transition between solid creep and liquid melt.
[[nodiscard]] double computeEffectiveShearViscosityPascalSeconds(const ShearViscosityInputs& inputs) noexcept;

// Evaluates ln(effectiveShearViscosity [Pa*s]) directly in log space using caller-cached reference logarithms,
// avoiding exp->log roundtrips when forming volume-weighted geometric mean viscosities across species.
// Returns NaN if inputs are invalid or non-positive.
[[nodiscard]] double computeLogEffectiveShearViscosityWithCachedLogs(const ShearViscosityInputs& inputs,
                                                                     double logLiquidReferenceViscosity,
                                                                     double logSolidReferenceViscosity) noexcept;

// Convenience overload reading solidus, liquidus, and viscosity parameters directly from MaterialEquationOfState.
[[nodiscard]] double computeEffectiveShearViscosityFromEquationOfState(
    const thermodynamics::MaterialEquationOfState& equation, double pressurePascals, double temperatureKelvin,
    double liquidFraction) noexcept;

// Evaluates laminar depth-integrated viscous shear dissipation power [W] over a finite-volume edge
// control area (edgeLengthMeters * centerDistanceMeters) for a Huppert (1982) parabolic film profile:
//   P_viscous = (3 * dynamicViscosity / effectiveDepth^3) * unitDischarge^2 * edgeLength * centerDistance.
[[nodiscard]] double computeViscousShearHeatingPowerWatts(double dynamicViscosityPascalSeconds,
                                                          double unitDischargeSquareMetersPerSecond,
                                                          double mobileDepthMeters, double edgeLengthMeters,
                                                          double centerDistanceMeters,
                                                          double minimumDepthMeters) noexcept;

} // namespace derivean::simulation::rheology
