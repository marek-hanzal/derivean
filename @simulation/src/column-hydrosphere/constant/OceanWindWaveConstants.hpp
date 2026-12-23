#pragma once

#include <array>
#include <cstddef>

namespace derivean::simulation::columnHydrosphere {

// Pierson & Moskowitz (1964) JGR 69(24) 5181-5190 fully developed wind-sea limits (docs/credits.md):
//   g * H_s / U_eq^2 <= 0.21,   f_p * U_eq / g >= 0.13.
inline constexpr double piersonMoskowitzDimensionlessSignificantHeight = 0.21;
inline constexpr double piersonMoskowitzDimensionlessPeakFrequency = 0.13;

// Hasselmann et al. (1973) JONSWAP fetch-limited growth & spectral shape (docs/credits.md):
//   tilde_H_s = 0.0016 * tilde_F^(1/2),   tilde_f_p = 3.5 * tilde_F^(-0.33),
//   peak enhancement gamma = 3.3 (sigma_a = 0.07 for omega <= omega_p, sigma_b = 0.09 for omega > omega_p).
inline constexpr double jonswapFetchHeightCoefficient = 0.0016;
inline constexpr double jonswapFetchPeakFrequencyCoefficient = 3.5;
inline constexpr double jonswapFetchPeakFrequencyExponent = -0.33;
inline constexpr double jonswapPeakEnhancementGamma = 3.3;
inline constexpr double jonswapSpectralWidthBelowPeak = 0.07;
inline constexpr double jonswapSpectralWidthAbovePeak = 0.09;

// Large & Pond (1981) JPO 11(3) 324-336 open-ocean 10 m neutral drag coefficient (docs/credits.md):
//   C_d(U_10) = 1.2e-3 for U_10 < 11 m/s; (0.49 + 0.065 * U_10) * 1e-3 for 11 <= U_10 <= 25 m/s; capped at 2.115e-3.
inline constexpr double largePondLowWindDragCoefficient = 1.2e-3;
inline constexpr double largePondTransitionWindSpeedMetersPerSecond = 11.0;
inline constexpr double largePondHighWindDragIntercept = 0.49e-3;
inline constexpr double largePondHighWindDragSlopeSecondsPerMeter = 0.065e-3;
inline constexpr double largePondMaximumDragCoefficient = 2.115e-3;

// Lorenz & Hayes (2012) Icarus 219(1) 468-475 planetary air/liquid density scaling references (docs/credits.md):
//   U_eq = U_10 * sqrt((rho_a / rho_w) / (rho_a_earth / rho_w_earth)).
inline constexpr double earthReferenceAirDensityKilogramsPerCubicMeter = 1.225;
inline constexpr double earthReferenceSeawaterDensityKilogramsPerCubicMeter = 1025.0;
inline constexpr double earthReferenceAirToWaterDensityRatio =
    earthReferenceAirDensityKilogramsPerCubicMeter / earthReferenceSeawaterDensityKilogramsPerCubicMeter;

// McCowan (1894) Phil. Mag. 38(233) 351-358 & Miche (1944) Ann. Ponts Chauss. 114 breaking height limits
// (docs/credits.md): H_b = min(0.78 * d, 0.142 * lambda * tanh(k * d)).
inline constexpr double mccowanDepthBreakingRatio = 0.78;
inline constexpr double micheSteepnessBreakingCoefficient = 0.142;

// Stokes (1847) 2nd-order finite-amplitude crest sharpening stability cap (prevents unphysical secondary trough in
// very shallow water prior to breaking) and Airy linear shoaling upper bound prior to breaking dissipation.
inline constexpr double maximumStokesSecondHarmonicAmplitudeRatio = 0.35;
inline constexpr double maximumAiryLinearShoalingGain = 2.2;

// Planetary ocean fetch bounds & consolidated pack-ice wind-stress blocking threshold.
inline constexpr double packIceWindFetchBlockingFraction = 0.85;
inline constexpr double packIceWindWaveDampingStartFraction = 0.65;
inline constexpr double maximumPlanetaryWaveFetchMeters = 1.5e6;
inline constexpr double maximumOceanWindSpeedMetersPerSecond = 45.0;
inline constexpr double minimumOceanWaveWaterDepthMeters = 0.05;

// Discrete logarithmic deep-water wavelength basis spanning crisp wind chop (10.5 m) to open-ocean swell (220 m).
inline constexpr std::size_t oceanWaveSpectralBandCount = 6U;
inline constexpr std::array<double, oceanWaveSpectralBandCount> oceanWaveDeepWavelengthsMeters{
    220.0, 118.0, 64.0, 35.0, 19.0, 10.5,
};

// Meylan, Bennetts & Kohout (2014) GRL 41(14) 5046-5051 Antarctic MIZ spectral energy attenuation (WAVEWATCH III
// IC4M2, docs/credits.md): alpha_E(f) = c_ice * (2.12e-3 * f^2 + 4.59e-2 * f^4) [1/m].
inline constexpr double meylanIceAttenuationQuadraticCoefficientSecondsSquaredPerMeter = 2.12e-3;
inline constexpr double meylanIceAttenuationQuarticCoefficientSecondsFourthPerMeter = 4.59e-2;
inline constexpr double meylanReferenceIceThicknessMeters = 1.0;
inline constexpr double maximumMarginalIceZonePropagationMeters = 3.0e5;

// Timco & Weeks (2010) Cold Regions Sci. Technol. 60(2) 107-129 first-year sea-ice flexural failure properties
// (docs/credits.md): nominal flexural strength 0.5 MPa, effective flexural modulus 5.0 GPa -> critical strain 1e-4.
inline constexpr double seaIceFlexuralStrengthPascals = 5.0e5;
inline constexpr double seaIceEffectiveFlexuralModulusPascals = 5.0e9;
inline constexpr double seaIceCriticalFlexuralStrain =
    seaIceFlexuralStrengthPascals / seaIceEffectiveFlexuralModulusPascals;

} // namespace derivean::simulation::columnHydrosphere
