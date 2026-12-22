#pragma once

#include <cstdint>

namespace derivean::simulation::columnAeolian {

// Shao & Lu (2000) JGR 105(D17) 22437-22443 Eq. 24 fluid threshold friction velocity constants (docs/credits.md):
//   u_*ft(d) = sqrt(A_N * (((rho_p - rho_a) / rho_a) * g * d + gamma / (rho_a * d)))
// Measured wind-tunnel calibration: A_N = 0.0123 (dimensionless), gamma in [1.65e-4, 5.0e-4] kg/s^2 (midrange 3.0e-4).
inline constexpr double shaoLuFluidThresholdCoefficient = 0.0123;
inline constexpr double shaoLuInterparticleCohesionKilogramsPerSecondSquared = 3.0e-4;
inline constexpr double referenceSilicateGrainDensityKilogramsPerCubicMeter = 2750.0;

// Kok et al. (2012) Rep. Prog. Phys. 75 106901 steady-state linear excess-stress saltation mass flux prefactor:
//   Q_salt = C_salt * (rho_a / g) * u_*t * <max(0, u^2 - u_*t^2)>  [kg/(m*s)].
inline constexpr double kokSaltationMassFluxCoefficient = 5.0;

// Planetary boundary-layer wind heat-engine dissipation constants (Lorenz 1967; Peixoto & Oort 1992; Pierrehumbert
// 2010; Greeley & Iversen 1985; docs/credits.md): ~0.8% of absorbed surface-reaching solar flux drives synoptic
// boundary-layer wind friction against surface aerodynamic drag C_d = 2.5e-3, attenuated in thin (< 20 mbar)
// radiatively-damped atmospheres and under optically thick cloud/greenhouse decks.
inline constexpr double planetaryWindMechanicalEfficiency = 0.008;
inline constexpr double surfaceAerodynamicDragCoefficient = 2.5e-3;
inline constexpr double thinAtmosphereRadiativeDampingPressurePascals = 2000.0;
// Dimensionless deep-atmosphere shortwave attenuation coefficient per unit thermal infrared optical depth: smoothly
// damps surface boundary-layer wind speeds under optically thick Venusian/Hadean cloud and greenhouse decks
// (1 / (1 + 0.12 * tau_IR)) without introducing a hard pressure cutoff.
inline constexpr double atmosphericShortwaveSurfaceWindAttenuationCoefficient = 0.12;
inline constexpr double maximumCharacteristicWindFrictionVelocityMetersPerSecond = 8.0;

// Bedrock-coupled aeolian abrasion & macro-scale topographic diffusivity calibration constants (Bagnold 1941; Greeley
// & Iversen 1985; Golombek et al. 2006, 2014; Fassett & Thomson 2014; docs/credits.md):
// - Small-crater abrasion ratio (craterAbrasionDiffusivity = (Q_salt / rho_p) * aeolianCraterAbrasionEfficiency):
//   gives ~3e-11 m^2/s (~1e-3 m^2/yr) on arid 1 bar Earth and ~2e-12 m^2/s (~6.8e-5 m^2/yr) on warm 215 K Mars
//   (dropping toward Golombek et al. 2014's ~1e-6 m^2/yr under colder/lower-insolation or higher-cohesion regimes).
// - Macro Voronoi relief smoothing ratio (macroDiffusivity = (Q_salt / rho_p) * aeolianMacroReliefTransportEfficiency):
//   gives ~1.8e-8 m^2/s (~0.57 m^2/yr) on dry 1 bar Earth (~900x weaker than humid fluvial continental denudation in
//   SpreadLowerCrust.hpp), gently beveling sharp scarps & impact rims over 100 Myr-1 Gyr without erasing continents.
// Sensitivity range [0.5x..2.0x] verified in ColumnAeolianAndEntryTests.cpp; uncalibrated outside dry rocky
// atmospheres.
inline constexpr double aeolianCraterAbrasionEfficiency = 3.5e-6;
inline constexpr double aeolianMacroReliefTransportEfficiency = 2.0e-3;
inline constexpr double maximumAeolianMacroDiffusivitySquareMetersPerSecond = 2.0e-7;
inline constexpr double maximumAeolianCraterDiffusivitySquareMetersPerSecond = 5.0e-10;

// Local column fracture/regolith erodibility modulation and explicit finite-volume CFL positivity guard.
inline constexpr double aeolianBrittleDamageErodibilityGain = 1.5;
inline constexpr double aeolianRegolithFluenceErodibilityGain = 1.0;
inline constexpr double aeolianRegolithSaturationFluencePerSquareKilometer = 0.001;
inline constexpr double aeolianExplicitStabilityNumber = 0.20;
inline constexpr double maximumAeolianDonorCrustFractionPerSubstep = 0.10;
inline constexpr std::uint32_t maximumAeolianSubstepCount = 32U;

} // namespace derivean::simulation::columnAeolian
