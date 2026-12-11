#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

#include <cstddef>
#include <cstdint>
#include <limits>
#include <numbers>

namespace derivean::simulation::secularThermal {

// Bulk Silicate Earth (BSE) mantle, iron core, magma ocean, and solid-state secular convection constants.
// Measured / literature planetary parameters (Section 1), DeRivean effective model-closure & calibration
// parameters (Section 2), and Year-0 initial-condition / solver numerical settings (Section 3) are separated
// explicitly. Full bibliography and derivations are maintained in docs/credits.md.

// --- 1. Measured & Literature Planetary Physical Parameters ---

// Planetary & core geometry and masses (Dziewonski & Anderson 1981 PREM, Table 1 & Section 5):
// PREM radii 6,371 / 3,480 / 1,221.5 km, core mass 1.940e24 kg, inner-core density 12,894 kg/m^3 (~12,900).
// Whole-mantle silicate mass excludes continental crust & hydrosphere (4.01e24 kg BSE vs ~4.034e24 kg total
// outer silicate shell in PREM; Turcotte & Schubert 2014 Appendix 2 / Ch. 4).
inline constexpr double planetReferenceRadiusMeters = 6'371'000.0;
inline constexpr double coreMantleBoundaryRadiusMeters = 3'480'000.0;
inline constexpr double coreMantleBoundarySurfaceAreaSquareMeters =
    4.0 * std::numbers::pi * coreMantleBoundaryRadiusMeters * coreMantleBoundaryRadiusMeters;
inline constexpr double mantleTotalMassKilograms = 4.01e24;
inline constexpr double coreTotalMassKilograms = 1.94e24;
inline constexpr double coreMassFraction = coreTotalMassKilograms / (coreTotalMassKilograms + mantleTotalMassKilograms);
inline constexpr double innerCoreReferenceDensityKilogramsPerCubicMeter = 12'900.0;

// Silicate mantle thermodynamic properties (Stacey & Davis 2008 Appendix F; Turcotte & Schubert 2014 Ch. 4 & 6;
// Solomatov 2000): whole-mantle isobaric c_p = 1,250 J/(kg*K), whole-mantle effective fusion enthalpy 600 kJ/kg
// (higher than shallow 1-bar peridotite 400 kJ/kg due to lower-mantle pressure), and rheological lockup phi = 0.40.
inline constexpr double mantleSpecificHeatCapacityJoulesPerKilogramKelvin = 1'250.0;
inline constexpr double mantleSilicateLatentHeatJoulesPerKilogram = 6.0e5;
inline constexpr double magmaOceanRheologicalLockupMeltFraction =
    0.40; // Solomatov (2000) critical crystal fraction ~0.6.

// Two-layer spherical mantle geometry & transport properties (Dziewonski & Anderson 1981 PREM 670 km discontinuity;
// Turcotte & Schubert 2014 Ch. 4 & 6; Schubert, Turcotte & Olson 2001; Mitrovica & Forte 2004):
// PREM 0-670 km shell holds 26.5-27.1% of mantle mass (representative 0.27) at ~3,550-3,600 kg/m^3 mean density.
inline constexpr double upperMantleMassFraction = 0.27;
inline constexpr double lowerMantleMassFraction = 1.0 - upperMantleMassFraction;
inline constexpr double upperMantleThicknessMeters = 670'000.0;
inline constexpr double mantleTotalThicknessMeters = planetReferenceRadiusMeters - coreMantleBoundaryRadiusMeters;
inline constexpr double lowerMantleThicknessMeters = mantleTotalThicknessMeters - upperMantleThicknessMeters;
// Fixed Earth-PREM shell contract: planetary radius must accommodate the full 3,480 km core + 2,891 km mantle.
inline constexpr double minimumSupportedPlanetRadiusMeters =
    coreMantleBoundaryRadiusMeters + mantleTotalThicknessMeters;
inline constexpr double upperMantleReferenceDensityKilogramsPerCubicMeter = 3'550.0;
inline constexpr double mantleThermalExpansivityPerKelvin =
    3.0e-5; // Typical upper/mid-mantle alpha (Turcotte & Schubert 2014 Ch. 6).
// Representative effective whole-mantle reference viscosity scale at 1,600 K (Mitrovica & Forte 2004 radial profile
// spans ~4e20 Pa*s in upper mantle to ~1e22 Pa*s in lower mantle; 2e21 Pa*s is the effective bulk closure reference).
inline constexpr double mantleReferenceDynamicViscosityPascalSeconds = 2.0e21;
// Representative silicate lattice conductivity & molecular diffusivity (Turcotte & Schubert 2014 Ch. 4 & 6:
// k_lith ~ 3 W/(m*K), k_mantle ~ 4 W/(m*K), kappa ~ 1e-6 m^2/s).
inline constexpr double mantleThermalConductivityWattsPerMeterKelvin = 4.0;
inline constexpr double mantleMolecularThermalDiffusivitySquareMetersPerSecond = 1.0e-6;
inline constexpr double lithosphereThermalConductivityWattsPerMeterKelvin = 3.0;

// Solid-state mantle reference scales & Arrhenius activation temperature:
// Present-day surface heat flow: Pollack et al. (1993) 44.2 TW (87 mW/m^2); Davies & Davies (2010) 47 +/- 2 TW
// (~92 mW/m^2), of which ~8.1 TW originates in continental crust (Dye 2012) and ~36-39 TW from the mantle + core.
// E_a = 300 kJ/mol (Korenaga 2008) / R = 8.314462618 J/(mol*K) -> 36,081.706 K.
inline constexpr double solidMantleReferencePotentialTemperatureKelvin = 1'600.0;
inline constexpr double solidMantleReferenceSurfaceTemperatureKelvin = 288.0;
inline constexpr double solidMantleReferenceHeatFluxWattsPerSquareMeter = 0.085;
inline constexpr double mantleActivationTemperatureKelvin = 36'081.706;

// Iron core thermodynamics (Labrosse 2015; Nimmo 2015; Stacey & Davis 2008):
// Representative iron-alloy c_p = 800 J/(kg*K) (literature range 750-840 J/(kg*K)), combined crystallization latent +
// compositional gravitational release ~1.20 MJ/kg, and adiabatic base temperature ratio ~1.62 across 2,891 km mantle.
inline constexpr double coreSpecificHeatCapacityJoulesPerKilogramKelvin = 800.0;
inline constexpr double innerCoreCrystallizationEnergyJoulesPerKilogram = 1.20e6;
inline constexpr double mantleAdiabaticBaseTemperatureRatio = 1.62;

// Bare basaltic silicate regolith optical properties prior to Phase 3 atmosphere/ocean layers
// (representative Bond albedo 0.12 and broadband thermal emissivity 0.92; Salisbury & D'Aria 1992).
inline constexpr double bareSilicateBondAlbedo = 0.12;
inline constexpr double bareSilicateEmissivity = 0.92;
inline constexpr double minimumPhysicalTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;

// --- 2. Effective Model-Closure & Calibration Parameters (DeRivean Closures, Not Direct Paper Measurements) ---

// Effective bulk-mantle potential-temperature solidus/liquidus bracket transitioning from deep magma ocean to
// solid-state convection near ~1,820 K potential temperature (Solomatov 2000).
inline constexpr double mantleEffectiveSolidusTemperatureKelvin = 1'820.0;
inline constexpr double mantleEffectiveLiquidusTemperatureKelvin = 2'420.0;

// Smoothstep melt-fraction transition [0.30, 0.55] and magma-ocean convective transfer slope (8 W/(m^2*K))
// bridging turbulent magma-ocean heat loss into Arrhenius solid-state convection without discontinuity.
inline constexpr double magmaOceanCouplingLowerMeltFraction = 0.30;
inline constexpr double magmaOceanCouplingUpperMeltFraction = 0.55;
inline constexpr double magmaOceanConvectiveTransferCoefficientWattsPerSquareMeterKelvin = 8.0;

// Effective Phase-1 gray volatile optical depth closure tau = 4000 * phi^2 (two-stream factor 1 / (1 + 0.75 * tau),
// inspired by Abe 1997 / Hamano et al. 2013): calibrated so global lockup occurs near ~0.9 Myr without an explicit
// conserved atmosphere reservoir (full outgassed steam-CO2 atmospheric inventory arrives in Phase 3).
// Thin chilled crusts below crustVolatileSealingThicknessMeters blend smoothly from mantle to crust melt fraction
// so radiative opacity is continuous as crust thickness approaches 0+.
inline constexpr double magmaOceanVolatileOpticalDepth = 4'000.0;
inline constexpr double crustVolatileSealingThicknessMeters = 100.0;

// Effective solid-state Nusselt-Rayleigh viscosity exponent calibrated for the two-layer crust-free BSE mantle
// (retains ~1,550 K upper / ~1,630 K lower mantle and ~36-40 TW mantle+core geothermal output at 4.5 Gyr;
// crustal radiogenic enrichment of ~8 TW per Dye 2012 enters with crustal differentiation in Phase 2).
inline constexpr double solidMantleViscosityNusseltExponent = 0.24;
inline constexpr double maximumThermalLithosphereThicknessMeters = 250'000.0;

// Effective parabolic inner-core growth closure (functional form R_ic ~ sqrt(T_onset - T_cmb) per Labrosse 2015):
// calibrated onset T_CMB = 4,180 K, 300 K cooling span, and 1,350 km scale radius reproduce Earth's ~1,220 km
// inner core (PREM) nucleating near ~3.2 Gyr alongside ~11 TW present-day CMB power (Lay, Hernlund & Buffett 2008: 5-15
// TW).
inline constexpr double innerCoreMaximumScaleRadiusMeters = 1'350'000.0;
inline constexpr double initialCoreMantleBoundaryTemperatureKelvin = 5'350.0;
inline constexpr double innerCoreNucleationCoreMantleBoundaryTemperatureKelvin = 4'180.0;
inline constexpr double innerCoreFullScaleCoolingSpanKelvin = 300.0;
inline constexpr double coreMantleBoundaryReferenceTemperatureDifferenceKelvin = 1'350.0;
// Two-part CMB heat transfer closure (total 5.8e-5 W/(m^2*K) -> 11.9 TW at dT_ref = 1,350 K, phi = 0):
// - Bidirectional Fourier conductive conductance across the ~154 km D'' thermal boundary layer (k_m / d_D'' ~ 2.6e-5),
//   active for both signs of dT so a hotter post-impact magma ocean conducts heat into a cooler core (2nd law).
// - Unidirectional supercritical convective boundary-layer transfer (3.2e-5 * magmaBoost * dT * (dT/dT_ref)^(1/3)),
//   active strictly for unstable bottom-heated dT > 0 (vanishes smoothly with zero slope at dT = 0).
inline constexpr double coreMantleBoundaryConductiveTransferCoefficientWattsPerSquareMeterKelvin = 2.6e-5;
inline constexpr double coreMantleBoundaryConvectiveTransferCoefficientWattsPerSquareMeterKelvin = 3.2e-5;
inline constexpr double coreMantleBoundaryMagmaOceanTransferBoostFactor = 2.0;

// Effective conductive rock thermal skin (~10 m basaltic skin: 2,900 kg/m^3 * 1,000 J/(kg*K) * 10 m)
// giving a physically well-posed surface heat capacity for implicit backward-Euler radiative balance.
inline constexpr double surfaceSkinHeatCapacityJoulesPerSquareMeterKelvin = 2.9e7;

// Two-layer spherical mantle convection closure parameters:
// - Critical Rayleigh-Benard number Ra_c = 27 * pi^4 / 4 (~657.51) for idealized stress-free, isothermal
//   boundaries (Rayleigh 1916; Chandrasekhar 1961 Ch. II Sec. 15), combined with DeRivean's smooth crossover
//   interpolation S(eps) = eps / (1 + eps^(2/3)) and closure prefactor 12.0 bridging Malkus-Veronis linear
//   onset to Ra^(1/3) boundary-layer scaling across the internal 670 km discontinuity.
// - Solid-state Arrhenius viscosity bounds spanning [1.0e19, 1.0e25] Pa*s (exact unclamped temperature window
//   1,161.4-2,091.4 K): the lower floor sits immediately below solid-state Arrhenius viscosity at Solomatov (2000)
//   rheological lockup phi = 0.40 (T_lockup = 2,079.8 K, eta_Arrh = 1.10e19 Pa*s), keeping solid and sub-lockup
//   mantle temperatures inside [1,161.4, 2,091.4] K unclamped while regularizing Brinkman creeping flow above lockup
//   where liquid magma-ocean turbulence dominates; the upper ceiling caps cold roots below 1,161.4 K.
// - Scalar spherical Brinkman screening length L_visc = 1,150 km (~0.40 * D_m) selecting planetary-scale
//   horizontal velocity modes (degree l ~ 4-6) independently of SCVT cell spacing (Brinkman 1949; Chandrasekhar 1961).
// - Prandtl mixing-length local eddy diffusivity coefficient c_eddy = 0.25 (Prandtl 1925) vanishing at zero local flow.
// - Gravity- and buoyancy-scaled magma-ocean turbulent vertical mixing across the internal 670 km interface (DeRivean
//   two-layer bulk-shell interfacial closure borrowing only the soft-turbulence Ra^(1/3) buoyancy scaling exponent
//   G_turb ~ (g * dT)^(1/3) from Solomatov 2000 / Lebrun et al. 2013 Sec. 2.2 Eq. 5, NOT their surface-flux prefactor):
//   G_turb = G_magma * w_magma(phi_interface) * (g / g_n)^(1/3) * (dT / dT_ref)^(1/3) for dT > 0, where
//   phi_interface = 2 * phi_u * phi_l / (phi_u + phi_l) is the Patankar (1980) series-resistance harmonic-mean
//   interface melt fraction. For a solidified upper mantle (phi_u = 0, T_u <= 1,820 K) above a liquid basal magma
//   ocean (phi_l = 1; Labrosse et al. 2007), phi_interface = 0 shuts off liquid turbulence identically and leaves only
//   solid-state Rayleigh-Benard + Fourier exchange; for sub-percolation states phi_u <= 3/17 (~0.1765, T_u <= 1,980.5 K
//   -> phi_interface <= 0.30) liquid turbulence also vanishes identically. For partially molten bulk upper-mantle
//   states phi_u in (3/17, 11/29) (T_u in (1,980.5, 2,071.3) K) sitting directly over a 100% liquid lower mantle, the
//   hot 670 km basal boundary layer exceeds the bulk-averaged T_u and transitions C1-smoothly into full liquid
//   overturning without an artificial decoupling cliff at a fixed bulk-average threshold. The effective mush closure
//   G_magma = 20 W/(m^2*K) at dT_ref = 50 K corresponds to crystal-mush viscosity eta_mush ~ 300 Pa*s (where even dT =
//   1e-12 K across 670 km gives Ra ~ 1e9 >> Ra_c, justifying continuous extrapolation to dT -> 0+ with zero flux and
//   zero slope at dT = 0). Convective HPE overturning follows exact parcel enthalpy balance q_conv = m_dot * (h(T_l) -
//   h(T_u)) -> m_dot = G_conv / c_p_eff using the exact secant effective specific heat c_p_eff = c_p + L_f * (phi(T_l)
//   - phi(T_u)) / (T_l - T_u).
inline constexpr double criticalRayleighBenardNumber =
    27.0 * std::numbers::pi * std::numbers::pi * std::numbers::pi * std::numbers::pi / 4.0;
inline constexpr double subgridVerticalNusseltPrefactor = 12.0;
inline constexpr double mantleMinimumConvectiveViscosityPascalSeconds = 1.0e19;
inline constexpr double mantleMaximumConvectiveViscosityPascalSeconds = 1.0e25;
inline constexpr double mantleViscousShearLengthScaleMeters = 1'150'000.0;
inline constexpr double mantleEddyDiffusivityMixingCoefficient = 0.25;
inline constexpr double magmaOceanVerticalMixingCoefficientWattsPerSquareMeterKelvin = 20.0;
inline constexpr double magmaOceanVerticalMixingReferenceTemperatureDifferenceKelvin = 50.0;

// --- 3. Deterministic Year-0 Initial Condition, Diagnostic Thresholds & Numerical Solver Budgets ---

inline constexpr std::uint64_t defaultPlanetImpactSeed = 42ULL;

// Year-0 post-Theia initial mantle potential temperature field: 3,600 K mean + zero-mean dipole (220 K),
// quadrupole/octupole harmonics (75 K), and smooth grid-independent degree-4..6 Legendre seeds (24 K).
inline constexpr double initialPostImpactMeanMantleTemperatureKelvin = 3'600.0;
inline constexpr double initialPostImpactDipoleAmplitudeKelvin = 220.0;
inline constexpr double initialPostImpactHarmonicAmplitudeKelvin = 75.0;
inline constexpr double initialPostImpactConvectionSeedAmplitudeKelvin = 24.0;

// Plume-head diagnostic detection thresholds (non-maximum suppression on upwelling peaks):
// >= +20 K above planetary mean, >= 25% of global peak upwelling, >= 1,200 km geodesic separation (~L_visc).
inline constexpr double activePlumeMinimumExcessTemperatureKelvin = 20.0;
inline constexpr double activePlumePeakUpwellingShareThreshold = 0.25;
inline constexpr double activePlumeMinimumSeparationMeters = 1'200'000.0;

// Numerical stability, solver tolerances, and iteration/subcycle safety budgets:
// - Courant cap 0.45 (< 0.5 safety margin on explicit upwind/diffusion); up to 1,024 advection subcycles per substep.
// - Conjugate-gradient true-residual tolerances: 1e-7 for smooth Brinkman potential (96 max iters),
//   1e-11 for strict-maximum-principle implicit lateral diffusion (2,048 max iters).
// - Conservation ledger acceptance tolerance: 1e-9 relative energy residual (typical drift ~1e-13).
inline constexpr double mantleConvectionMaximumCourantNumber = 0.45;
inline constexpr std::size_t mantleMaximumAdvectionSubcycles = 1'024U;
inline constexpr double mantleConvectionPotentialRelativeTolerance = 1.0e-7;
inline constexpr double mantleImplicitDiffusionRelativeTolerance = 1.0e-11;
inline constexpr std::uint32_t mantleConvectionPotentialMaximumIterations = 96U;
inline constexpr std::uint32_t mantleImplicitDiffusionMaximumIterations = 2'048U;
inline constexpr double secularEnergyBalanceRelativeTolerance = 1.0e-9;
// Per-substep stored-state FP64 rounding tolerance (2 ULPs of total stored planet energy, ~4.44e-16):
// covers <= 0.5 ULP rounding per reservoir (upper mantle, lower mantle, core) without masking multi-ULP leaks.
inline constexpr double secularSubstepStoredEnergyRoundingTolerance = 2.0 * std::numeric_limits<double>::epsilon();

} // namespace derivean::simulation::secularThermal
