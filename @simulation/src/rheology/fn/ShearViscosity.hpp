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

// Evaluates data-driven effective shear viscosity [Pa*s] combining smooth Arrhenius temperature dependence
// with the Costa et al. (2009) log-space crystal-fraction transition between solid creep and liquid melt.
[[nodiscard]] double computeEffectiveShearViscosityPascalSeconds(const ShearViscosityInputs& inputs) noexcept;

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
