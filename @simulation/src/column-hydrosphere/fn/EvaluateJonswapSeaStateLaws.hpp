#pragma once

namespace derivean::simulation::columnHydrosphere {

// Large & Pond (1981) JPO 11(3) 324-336 open-ocean 10 m neutral drag coefficient C_d(U_10).
[[nodiscard]] double evaluateLargePondOpenOceanDragCoefficient(double windSpeedTenMetersPerSecond) noexcept;

// Solves C_d_ocean(U_10) * U_10^3 = u_*_land^3 / sqrt(C_d_land) for open-ocean 10 m wind speed U_10 [m/s]
// sharing the exact planetary heat-engine dissipation rate of columnAeolian (Large & Pond 1981; Lorenz 1967).
[[nodiscard]] double solveLargePondOpenOceanWindSpeedMetersPerSecond(
    double landFrictionVelocityMetersPerSecond) noexcept;

// Lorenz & Hayes (2012) Icarus 219(1) 468-475 density-scaled Earth-equivalent wind speed U_eq [m/s].
[[nodiscard]] double computeLorenzHayesEquivalentWindSpeedMetersPerSecond(
    double windSpeedTenMetersPerSecond, double airDensityKilogramsPerCubicMeter,
    double waterDensityKilogramsPerCubicMeter) noexcept;

// Hasselmann et al. (1973) JONSWAP fetch-limited wind-sea growth bounded by Pierson & Moskowitz (1964) full
// development (docs/credits.md).
void evaluateJonswapSeaState(double equivalentWindSpeedMetersPerSecond, double fetchMeters,
                             double surfaceGravityMetersPerSecondSquared, double& significantWaveHeightMetersOut,
                             double& peakWavePeriodSecondsOut, double& peakWavelengthMetersOut) noexcept;

// Solves the finite-depth linear gravity-wave dispersion relation omega^2 = g * k * tanh(k * d) using Fenton & McKee
// (1990) Eq. 20 initial guess + safeguarded Newton-Raphson refinement (relative residual < 1e-12 across all depths).
[[nodiscard]] double solveFentonMcKeeWavenumberRadiansPerMeter(double angularFrequencyRadiansPerSecond,
                                                               double waterDepthMeters,
                                                               double surfaceGravityMetersPerSecondSquared) noexcept;

// Evaluates exact Airy linear shoaling coefficient K_s = sqrt(c_g0 / c_g(k, d)) bounded by
// maximumAiryLinearShoalingGain.
[[nodiscard]] double evaluateAiryLinearShoalingCoefficient(double wavenumberRadiansPerMeter, double waterDepthMeters,
                                                           double angularFrequencyRadiansPerSecond,
                                                           double surfaceGravityMetersPerSecondSquared) noexcept;

// Evaluates McCowan (1894) depth-limited and Miche (1944) steepness-limited breaking wave height H_b [m].
[[nodiscard]] double evaluateMcCowanMicheBreakingHeightMeters(double wavenumberRadiansPerMeter,
                                                              double waterDepthMeters) noexcept;

// Evaluates dimensionless Hasselmann et al. (1973) JONSWAP spectral energy density shape S_J(omega / omega_p; gamma).
[[nodiscard]] double evaluateJonswapSpectralShape(double angularFrequencyRadiansPerSecond,
                                                  double peakAngularFrequencyRadiansPerSecond,
                                                  double peakEnhancementGamma) noexcept;

// Finite-depth Stokes (1847) 2nd-order harmonic factor chi(kd) = cosh(kd) * (2 + cosh(2*kd)) / (2 * sinh(kd)^3).
[[nodiscard]] double evaluateStokesSecondOrderFactor(double dimensionlessDepth) noexcept;

void evaluateShallowBandShoalingAndStokes(double localWavenumberRadiansPerMeter, double waterDepthMeters,
                                          double& shoalingGainOut, double& stokesFactorOut) noexcept;

} // namespace derivean::simulation::columnHydrosphere
