#pragma once

#include "atmosphere-state/constant/AtmosphereConstants.hpp"
#include "chronology/constant/JulianTime.hpp"
#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"

#include <cstdint>

namespace derivean::simulation::columnAeolian {

// Shao & Lu (2000) JGR 105(D17) 22437-22443 Eq. 24 fluid threshold friction velocity constants (docs/credits.md):
//   u_*ft(d) = sqrt(A_N * (((rho_p - rho_a) / rho_a) * g * d + gamma / (rho_a * d)))
// Measured wind-tunnel calibration: A_N = 0.0123 (dimensionless), gamma in [1.65e-4, 5.0e-4] kg/s^2 (midrange 3.0e-4).
inline constexpr double shaoLuFluidThresholdCoefficient = 0.0123;
inline constexpr double shaoLuInterparticleCohesionKilogramsPerSecondSquared = 3.0e-4;
inline constexpr double referenceSilicateGrainDensityKilogramsPerCubicMeter = 2750.0;

// Bagnold (1941) / Kok et al. (2012) Rep. Prog. Phys. 75 106901 §2.3.2 & Eq. 2.21 impact-to-fluid threshold ratio and
// steady-state linear excess-stress saltation mass flux prefactor:
//   u_*it = 0.80 * u_*ft
//   Q_salt = C_salt * (rho_a / g) * u_*it * <max(0, u^2 - u_*it^2)>  [kg/(m*s)].
// Documented simplification: 0.80 is Earth's Bagnold (1941) / Kok et al. (2012 §2.3.2) ratio, whereas on low-density
// Mars u_*it / u_*ft ~ 0.1-0.2 (Kok 2010, reviewed in Kok et al. 2012 §2.3.2) and on dense Venus u_*it ~= u_*ft.
// Adopting the global Earth ratio keeps the threshold law single-parameter across planetary pressures, and its Mars
// flux scaling is calibrated against Golombek et al. (2014).
inline constexpr double kokImpactToFluidThresholdRatio = 0.80;
inline constexpr double kokSaltationMassFluxCoefficient = 5.0;

// Planetary boundary-layer wind heat-engine dissipation constants (Lorenz 1967; Peixoto & Oort 1992; Pierrehumbert
// 2010; Greeley & Iversen 1985; docs/credits.md): ~0.8% of absorbed surface-reaching solar flux drives synoptic
// boundary-layer wind friction against surface aerodynamic drag C_d = 2.5e-3, attenuated quadratically as P -> 0+
// across thin (< 17.5 mbar) radiatively-damped atmospheres (eliminating the P -> 0+ friction-velocity jump), modulated
// smoothly by baroclinic thermal-wind enthalpy scaling (c_iso^2 = P / rho_a = R * T_s / M_bar, normalized to 1.0 on
// 288 K Earth air), and damped under optically thick cloud/greenhouse decks.
inline constexpr double planetaryWindMechanicalEfficiency = 0.008;
inline constexpr double surfaceAerodynamicDragCoefficient = 2.5e-3;
inline constexpr double thinAtmosphereRadiativeDampingPressurePascals = 1750.0;
inline constexpr double referenceEarthSurfaceTemperatureKelvin = 288.0;
inline constexpr double referenceEarthIsothermalSoundSpeedSquaredMetersSquaredPerSecondSquared =
    (material::universalGasConstantJoulesPerMoleKelvin * referenceEarthSurfaceTemperatureKelvin) /
    atmosphereState::earthReferenceAirMolarMassKilogramsPerMole;
// Dimensionless deep-atmosphere shortwave attenuation coefficient per unit thermal infrared optical depth: smoothly
// damps surface boundary-layer wind speeds under optically thick Venusian/Hadean cloud and greenhouse decks
// (1 / (1 + 0.12 * tau_IR)) without introducing a hard pressure cutoff.
inline constexpr double atmosphericShortwaveSurfaceWindAttenuationCoefficient = 0.12;
inline constexpr double maximumCharacteristicWindFrictionVelocityMetersPerSecond = 8.0;

// Unified bedrock-coupled aeolian crater abrasion & macro-scale topographic diffusivity calibration constants (Bagnold
// 1941; Greeley & Iversen 1985; Golombek et al. 2006, 2014; Fassett & Thomson 2014; docs/credits.md):
// Both diffusivities derive from the same Kok/Shao-Lu loose-sand volumetric saltation flux (Q_salt / rho_p) [m^2/s]
// with sharp unconsolidated crater rims abrading faster than consolidated continental bedrock shields
// (craterAbrasionDiffusivity >= macroTopographicDiffusivity):
// - Crater rim abrasion efficiency: yields ~1.0e-6 m^2/yr (~3.2e-14 m^2/s) on 6 mbar 215 K Mars matching Golombek et
//   al. (2014) Amazonian Meridiani Planum degradation (~8.5e-7 m^2/yr at colder 190 K, ~6.0e-8 m^2/yr at lower cold
//   insolation) and ~8.5e-4 m^2/yr (~2.7e-11 m^2/s) on dry 1 bar Earth.
// - Macro landscape relief smoothing efficiency: consolidated bedrock diffusivity (~0.43x loose crater-rim regolith),
//   yielding ~3.6e-4 m^2/yr (~1.15e-11 m^2/s) on dry 1 bar Earth and ~4.3e-7 m^2/yr on 6 mbar Mars.
// Sensitivity range [0.5x..2.0x] verified in ColumnAeolianAndEntryTests.cpp; uncalibrated outside dry rocky
// atmospheres.
inline constexpr double aeolianCraterAbrasionEfficiency = 3.5e-6;
inline constexpr double aeolianMacroReliefTransportEfficiency = 1.5e-6;
inline constexpr double maximumAeolianCraterDiffusivitySquareMetersPerSecond = 5.0e-10;
inline constexpr double maximumAeolianMacroDiffusivitySquareMetersPerSecond = 2.5e-10;

// Coastal subaerial exposure shoreline transition width and consolidated silicate bedrock floor preventing aeolian
// wind transport from stripping thin oceanic/primordial basalt down to bare exposed mantle.
inline constexpr double aeolianCoastalShorelineTaperMeters = 50.0;
inline constexpr double minimumErodibleSilicateCrustThicknessMeters = 500.0;

// Local column fracture/regolith erodibility modulation and explicit finite-volume CFL positivity guard.
// Shares the authoritative 0.0008 craters/km^2 impact-gardened regolith saturation fluence with crustalImpacts.
inline constexpr double aeolianBrittleDamageErodibilityGain = 1.5;
inline constexpr double aeolianRegolithFluenceErodibilityGain = 1.0;
inline constexpr double aeolianRegolithSaturationFluencePerSquareKilometer =
    crustalImpacts::gardenedRegolithSaturationFluencePerSquareKilometer;
inline constexpr double aeolianExplicitStabilityNumber = 0.20;
inline constexpr double maximumAeolianDonorCrustFractionPerSubstep = 0.10;
inline constexpr std::uint32_t maximumAeolianSubstepCount = 32U;

// Fecan, Marticorena & Bergametti (1999) Ann. Geophys. 17(1) 149-157 Eqs. 14-15 soil-moisture threshold cohesion:
//   u_*ft_wet / u_*ft_dry = sqrt(1 + 1.21 * (w - w')^0.68) for w > w' (gravimetric moisture w, w' in percent).
// Reference sandy silicate regolith (~3% clay -> w' = 0.0014 * 3^2 + 0.17 * 3 = 0.5226%), paired with Budyko (1974)
// steady-state topsoil wetness closure (field capacity ~18% gravimetric water content in humid climates).
inline constexpr double fecanMoistureCohesionCoefficient = 1.21;
inline constexpr double fecanMoistureCohesionExponent = 0.68;
inline constexpr double fecanSilicateSandThresholdMoisturePercent = 0.5226;
inline constexpr double topsoilFieldCapacityMoisturePercent = 18.0;
inline constexpr double topsoilWetnessHalfAridityIndex = 0.75;
inline constexpr double topsoilWettingPrecipitationScaleMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;

// Andreotti, Claudin & Douady (2002) EPJB 28:321-352 & Claudin & Andreotti (2006) EPSL 252:30-44 aerodynamic drag
// length L_drag = (rho_p / rho_a) * d_opt governing elementary dune wavelength lambda_dune ~ 53 * L_drag, plus
// reference saltation flux floor for normalized erg/deflation bedform diagnostics across thin and dense atmospheres.
inline constexpr double andreottiElementaryDuneWavelengthDragLengthRatio = 53.0;
inline constexpr double minimumReferenceSaltationMassFluxKilogramsPerMeterSecond = 1.0e-6;

// Dry convective desert boundary-layer gust/thermal friction velocity parameterization (Rennó & Ingersoll 1996; Kok et
// al. 2012; Shao & Lu 2000; docs/credits.md): warm, arid daytime boundary layers (> 292 K, Budyko aridity > 1.2)
// generate convective eddies and dust-devil gusts even where climatological mean subtropical winds slacken; strictly
// zero in cool, frozen, humid, or vacuum regimes.
inline constexpr double dryConvectiveGustLowerAridityIndex = 1.2;
inline constexpr double dryConvectiveGustUpperAridityIndex = 3.5;
inline constexpr double dryConvectiveGustLowerTemperatureKelvin = 292.0;
inline constexpr double dryConvectiveGustUpperTemperatureKelvin = 312.0;
inline constexpr double dryConvectiveGustCharacteristicVelocityRatio = 0.42;

// Raupach, Gillette & Leys (1993) JGR 98(D2) 3023-3029 & Okin (2008) JGR 113 F02S10 aeolian vegetation shear-stress
// partitioning: roughness frontal area index lambda = 0.35 * leafAreaIndex; exact Raupach stress ratio
//   R_raupach = 1 / sqrt((1 - m * sigma * lambda) * (1 + m * beta * lambda))   (m = 0.5, sigma = 1.0, beta = 90.0)
// in the sparse-to-moderate cover domain (lambda <= 0.40), joined C^1-smoothly to Okin exponential wind-shielding
// asymptotic decay down to a strictly positive closed-canopy floor R_minimum = 0.08.
inline constexpr double aeolianVegetationFrontalAreaPerLeafAreaIndex = 0.35;
inline constexpr double raupachSpatialStressUniformityParameter = 0.5;
inline constexpr double raupachBasalToFrontalAreaRatio = 1.0;
inline constexpr double raupachElementToSurfaceDragRatio = 90.0;
inline constexpr double raupachOkinTransitionRoughnessDensity = 0.40;
inline constexpr double minimumAeolianVegetationStressRatio = 0.08;

} // namespace derivean::simulation::columnAeolian
