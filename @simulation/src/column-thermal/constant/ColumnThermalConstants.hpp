#pragma once

#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "rheology/fn/MeltMobility.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

namespace derivean::simulation::columnThermal {

// Cosmic microwave background radiation temperature re-exported from canonical material constants.
inline constexpr double cosmicMicrowaveBackgroundTemperatureKelvin =
    material::cosmicMicrowaveBackgroundTemperatureKelvin;

// Solomatov (2000) Eq. 11 / Lebrun et al. (2013) Eq. 8 soft-turbulence Nusselt prefactor (Nu = 0.089 * Ra^(1/3)),
// Solomatov (2000) Eq. 12 turbulent convective velocity prefactor (u_c = 0.6 * (alpha*g*F*H/(rho*c_p))^(1/3)),
// DeRivean Prandtl mixing-length horizontal eddy closure scales (eddy coefficient 0.1, critical Reynolds number 1000),
// North (1975) degree-2 spherical-harmonic P_2 Laplacian eigenvalue l(l + 1) = 6, and Karki & Stixrude (2010) / Lebrun
// et al. (2013) Eq. 12 Vogel-Fulcher-Tammann liquid silicate melt viscosity (docs/credits.md).
inline constexpr double turbulentMagmaConvectionNusseltPrefactor = 0.089;
inline constexpr double turbulentMagmaConvectiveVelocityPrefactor = 0.6;
inline constexpr double turbulentMagmaMixingLengthEddyCoefficient = 0.1;
inline constexpr double turbulentMagmaEddyCriticalReynoldsNumber = 1000.0;
inline constexpr double degreeTwoSphericalLaplacianEigenvalue = 6.0;
inline constexpr double liquidSilicateViscosityPrefactorPascalSeconds = 0.00024;
inline constexpr double liquidSilicateViscosityActivationTemperatureKelvin = 4600.0;
inline constexpr double liquidSilicateViscosityOffsetTemperatureKelvin = 1000.0;
inline constexpr double minimumLiquidSilicateViscosityTemperatureKelvin = 1450.0;
inline constexpr double minimumTurbulentBoundaryTemperatureDropKelvin = 1.0;
inline constexpr double minimumMantleCrustTurbulentTemperatureDropKelvin = 10.0;

// Rheological lock-up transition width for smooth erf mobility (Costa et al. 2009; docs/credits.md).
inline constexpr double meltMobilityTransitionWidth = rheology::defaultRheologicalTransitionWidth;

// Minimum melt mobility activating turbulent magma-ocean boundary-layer convection and midpoint Picard re-solve:
// below 1e-4 (phi <= 0.19), solid-state conduction differs by < 0.1% and blends continuously from 0.0 at threshold.
inline constexpr double minimumTurbulentMagmaConvectionMobility = 1.0e-4;

// Present-day asymptotic oceanic thermal lithosphere thickness at reference 1600 K upper mantle (Parsons & Sclater
// 1977; Stein & Stein 1992). Intentional simplification: omits explicit (g * Delta T)^(-1/3) gravity/contrast factor in
// Ra.
inline constexpr double referenceEquilibriumLithosphereThicknessMeters = 95'000.0;
inline constexpr double referenceConvectingMantleTemperatureKelvin =
    thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;
inline constexpr double minimumEquilibriumLithosphereThicknessMeters = 8'000.0;

// Intentional simplification (replaces full spherical lower-mantle boundary-layer scaling): fixed 100 km Earth-scale
// D'' thermal boundary layer thickness (Lay, Hernlund & Buffett 2008; docs/credits.md). Valid for Earth-mass cores;
// clamped to <= 0.5 * coreRadiusMeters for small planetary cores.
inline constexpr double referenceCoreMantleBoundaryLayerThicknessMeters = 100'000.0;

// Mantle-lithosphere thermal diffusivity kappa = k_mantle / (rho_mantle * c_p,mantle) = 1.010e-6 m^2/s
// (reconciled with docs/credits.md and Turcotte & Schubert 2014 Ch. 4).
inline constexpr double lithosphereThermalDiffusivitySquareMetersPerSecond =
    planetColumns::mantleThermalConductivityWattsPerMeterKelvin /
    (planetColumns::referenceMantleDensityKilogramsPerCubicMeter *
     planetColumns::mantleSpecificHeatCapacityJoulesPerKilogramKelvin);

// Thermal remelting timescale for smooth lithosphere thinning above rheological lock-up (~10 kyr convective erosion).
inline constexpr double moltenLithosphereErosionTimescaleSeconds =
    planetColumns::moltenLithosphereErosionTimescaleSeconds;

// Compact-support C^1 rheological lock-up ramps separating shallow crustal melt (Costa et al. 2009 phi_c = 0.40)
// from 3 GPa (~90 km) reference upper-mantle magma-ocean disaggregation: Early Archean solid-state komatiite plumes
// (T_p ~ 1,950-2,040 K; Herzberg, Condie & Korenaga 2010) reach phi_m(3 GPa) ~ 0.48-0.65 while remaining sub-solidus
// beneath 120-200 km cratonic keels (P_LAB ~ 4-6.5 GPa), so gating convective magma-ocean keel destruction across
// [0.68, 0.85] (T_m ~ 2,053-2,140 K at 3 GPa) prevents hollow-ring Archean keel erosion while eroding zombie keels
// cleanly over genuinely liquid magma oceans (T_m >= 2,140 K).
inline constexpr double crustLithosphereLockupRampLowerFraction = 0.32;
inline constexpr double crustLithosphereLockupRampUpperFraction = 0.48;
inline constexpr double mantleLithosphereLockupRampLowerFraction = 0.68;
inline constexpr double mantleLithosphereLockupRampUpperFraction = 0.85;

} // namespace derivean::simulation::columnThermal
