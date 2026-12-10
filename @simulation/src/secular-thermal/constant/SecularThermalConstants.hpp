#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

#include <cstddef>
#include <cstdint>
#include <numbers>

namespace derivean::simulation::secularThermal {

// Bulk Silicate Earth (BSE) mantle, iron core, magma ocean, and solid-state secular convection constants.
// Measured physical parameters and effective model-closure parameters are separated explicitly below.
// Full bibliography in docs/credits.md.

// --- 1. Measured & Literature Planetary Physical Parameters ---

// Planetary & core geometry and masses (Dziewonski & Anderson 1981 PREM, Table 1 & Section 5).
inline constexpr double planetReferenceRadiusMeters = 6'371'000.0;
inline constexpr double coreMantleBoundaryRadiusMeters = 3'480'000.0;
inline constexpr double coreMantleBoundarySurfaceAreaSquareMeters =
    4.0 * std::numbers::pi * coreMantleBoundaryRadiusMeters * coreMantleBoundaryRadiusMeters;
inline constexpr double mantleTotalMassKilograms = 4.01e24;
inline constexpr double coreTotalMassKilograms = 1.94e24;
inline constexpr double innerCoreReferenceDensityKilogramsPerCubicMeter = 12'900.0;

// Silicate mantle thermodynamic properties (Stacey & Davis 2008; Turcotte & Schubert 2014; Solomatov 2000).
// Whole-mantle fusion enthalpy (600 kJ/kg) exceeds shallow peridotite (400 kJ/kg) due to lower-mantle pressure.
inline constexpr double mantleSpecificHeatCapacityJoulesPerKilogramKelvin = 1'250.0;
inline constexpr double mantleSilicateLatentHeatJoulesPerKilogram = 6.0e5;
inline constexpr double magmaOceanRheologicalLockupMeltFraction = 0.40; // Solomatov (2000) critical crystal fraction ~0.6.

// Two-layer spherical mantle geometry & convection properties (Dziewonski & Anderson 1981 PREM 670 km boundary;
// Turcotte & Schubert 2014 Ch. 6; Schubert, Turcotte & Olson 2001; Mitrovica & Forte 2004).
inline constexpr double upperMantleMassFraction = 0.27;
inline constexpr double lowerMantleMassFraction = 1.0 - upperMantleMassFraction;
inline constexpr double upperMantleThicknessMeters = 670'000.0;
inline constexpr double minimumSupportedPlanetRadiusMeters =
    coreMantleBoundaryRadiusMeters + upperMantleThicknessMeters;
inline constexpr double mantleTotalThicknessMeters =
    planetReferenceRadiusMeters - coreMantleBoundaryRadiusMeters;
inline constexpr double upperMantleReferenceDensityKilogramsPerCubicMeter = 3'550.0;
inline constexpr double mantleThermalExpansivityPerKelvin = 3.0e-5;
inline constexpr double mantleReferenceDynamicViscosityPascalSeconds = 2.0e21;
// Effective model-closure bounds on solid-state/mush viscosity (preventing unphysical runaway
// speeds in hot Hadean/Archean plumes or numerical stalling in cold roots).
inline constexpr double mantleMinimumConvectiveViscosityPascalSeconds = 2.5e20;
inline constexpr double mantleMaximumConvectiveViscosityPascalSeconds = 1.0e24;
inline constexpr double mantleThermalConductivityWattsPerMeterKelvin = 4.0;
inline constexpr double mantleMolecularThermalDiffusivitySquareMetersPerSecond = 1.0e-6;

// Solid-state mantle convection reference scale (Korenaga 2008; Schubert, Turcotte & Olson 2001;
// Pollack, Hurter & Johnson 1993: 44.2 TW / 87 mW/m^2; Davies & Davies 2010: 47 +/- 2 TW / ~92 mW/m^2).
inline constexpr double solidMantleReferencePotentialTemperatureKelvin = 1'600.0;
inline constexpr double solidMantleReferenceSurfaceTemperatureKelvin = 288.0;
inline constexpr double solidMantleReferenceHeatFluxWattsPerSquareMeter = 0.085;
inline constexpr double mantleActivationTemperatureKelvin = 36'081.4; // E_a / R for E_a = 300 kJ/mol (Korenaga 2008).
inline constexpr double lithosphereThermalConductivityWattsPerMeterKelvin = 3.0; // Turcotte & Schubert (2014) Ch. 4.

// Iron core thermodynamics (mid-range c_p = 800 J/(kg*K) between Labrosse 2015 Table 1 [750] and Nimmo 2015 [840];
// effective crystallization + gravitational release ~1.2 MJ/kg per Labrosse 2015 / Nimmo 2015).
inline constexpr double coreSpecificHeatCapacityJoulesPerKilogramKelvin = 800.0;
inline constexpr double innerCoreCrystallizationEnergyJoulesPerKilogram = 1.20e6;
inline constexpr double mantleAdiabaticBaseTemperatureRatio = 1.62; // Adiabatic compression across 2,890 km mantle (Stacey & Davis 2008).

// Bare silicate surface radiative properties (basaltic regolith albedo 0.12, emissivity 0.92;
// Turcotte & Schubert 2014; prior to Phase 3 atmosphere/ocean layers).
inline constexpr double bareSilicateBondAlbedo = 0.12;
inline constexpr double bareSilicateEmissivity = 0.92;
inline constexpr double minimumPhysicalTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;

// --- 2. Effective Model-Closure & Calibration Parameters ---

// Effective bulk-mantle potential-temperature solidus/liquidus bracket calibrated to transition from
// deep magma ocean to solid-state convection near ~1,820 K potential temperature (Solomatov 2000).
inline constexpr double mantleEffectiveSolidusTemperatureKelvin = 1'820.0;
inline constexpr double mantleEffectiveLiquidusTemperatureKelvin = 2'420.0;

// Smoothstep melt-fraction transition [0.30, 0.55] and convective transfer slope (8 W/(m^2*K))
// bridging turbulent magma-ocean heat loss into Arrhenius solid-state convection without discontinuity.
inline constexpr double magmaOceanCouplingLowerMeltFraction = 0.30;
inline constexpr double magmaOceanCouplingUpperMeltFraction = 0.55;
inline constexpr double magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin = 8.0;

// Effective two-stream gray volatile optical depth tau = 4000 * phi^2 (Abe 1997; Hamano et al. 2013):
// quadratic scaling with melt fraction models outgassed steam-CO2 blanketing during the molten phase
// and is calibrated so global rheological lockup occurs near ~0.9 Myr (literature range 0.2 - 10 Myr).
inline constexpr double magmaOceanVolatileOpticalDepth = 4'000.0;

// Solid-state Nusselt-Rayleigh viscosity exponent calibrated to retain ~1,580 K mantle potential temperature
// and ~40-44 TW surface heat flow at 4.5 Gyr alongside 4-isotope BSE radiogenic decay (Korenaga 2008).
inline constexpr double solidMantleViscosityNusseltExponent = 0.24;
inline constexpr double maximumThermalLithosphereThicknessMeters = 250'000.0;

// Parabolic inner-core growth calibration (Labrosse 2015): onset at T_CMB = 4,180 K with 300 K cooling span
// and 1,350 km scale radius reproduces Earth's ~1,220 km inner core (PREM) nucleating around ~3.3 Gyr.
inline constexpr double innerCoreMaximumScaleRadiusMeters = 1'350'000.0;
inline constexpr double initialCoreMantleBoundaryTemperatureKelvin = 5'350.0;
inline constexpr double innerCoreNucleationCoreMantleBoundaryTemperatureKelvin = 4'180.0;
inline constexpr double innerCoreFullScaleCoolingSpanKelvin = 300.0;
inline constexpr double coreMantleBoundaryReferenceTemperatureDifferenceKelvin = 1'350.0;
// Calibrated effective core-mantle boundary thermal boundary layer conductance yielding ~12 TW at 4.5 Gyr
// (within Lay, Hernlund & Buffett 2008's 5 - 15 TW constraint) with 2x boost during magma-ocean coupling.
inline constexpr double coreMantleBoundarySolidHeatTransferCoefficientWattsPerSquareMeterKelvin = 5.8e-5;
inline constexpr double coreMantleBoundaryMagmaOceanTransferBoostFactor = 2.0;

// Effective conductive rock thermal skin (~10 m basaltic skin: 2,900 kg/m^3 * 1,000 J/(kg*K) * 10 m)
// giving a physically well-posed surface heat capacity for implicit backward-Euler radiative balance.
inline constexpr double surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin = 2.9e7;

// Two-layer spherical mantle convection closure parameters:
// - Critical Rayleigh-Benard number Ra_c = 27 * pi^4 / 4 for idealized stress-free, isothermal
//   boundaries (Rayleigh 1916; Chandrasekhar 1961 Ch. II Sec. 15) with Malkus-Veronis (1958)
//   crossover scaling for sub-grid vertical boundary-layer exchange across the 670 km interface.
// - Scalar spherical Brinkman screened-Helmholtz length scale (~D_m / 2.5; Brinkman 1949;
//   Chandrasekhar 1961) selecting planetary-scale convective cells independently of SCVT spacing.
// - Prandtl mixing-length sub-grid eddy diffusivity (Prandtl 1925) damping unresolved harmonics
//   while vanishing identically at zero flow.
// - Buoyancy-driven magma-ocean turbulent vertical mixing smoothly couples upper/lower mantle above lockup.
inline constexpr double criticalRayleighBenardNumber =
    27.0 * std::numbers::pi * std::numbers::pi * std::numbers::pi * std::numbers::pi / 4.0;
inline constexpr double subgridVerticalNusseltPrefactor = 12.0;
inline constexpr double mantleViscousShearLengthScaleMeters = 1'150'000.0;
inline constexpr double mantleEddyDiffusivityMixingCoefficient = 0.25;
inline constexpr double magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin = 20.0;
inline constexpr double mantleConvectionMaximumCourantNumber = 0.45;
inline constexpr std::size_t mantleMaximumAdvectionSubcycles = 1'024U;
inline constexpr double mantleConvectionPotentialRelativeTolerance = 1.0e-7;
inline constexpr double mantleImplicitDiffusionRelativeTolerance = 1.0e-11;
inline constexpr std::uint32_t mantleConvectionPotentialMaximumIterations = 96U;
inline constexpr std::uint32_t mantleImplicitDiffusionMaximumIterations = 2'048U;
inline constexpr double activePlumeMinimumExcessTemperatureKelvin = 20.0;
inline constexpr double activePlumePeakUpwellingShareThreshold = 0.25;
inline constexpr double activePlumeMinimumSeparationMeters = 1'200'000.0;

// --- 3. Deterministic Year-0 Post-Theia Initial Condition & Numerical Tolerances ---

inline constexpr double initialPostImpactMeanMantleTemperatureKelvin = 3'600.0;
inline constexpr double initialPostImpactDipoleAmplitudeKelvin = 220.0;
inline constexpr double initialPostImpactHarmonicAmplitudeKelvin = 75.0;
inline constexpr double initialPostImpactConvectionSeedAmplitudeKelvin = 24.0;

inline constexpr double secularEnergyBalanceRelativeTolerance = 1.0e-9;

} // namespace derivean::simulation::secularThermal
