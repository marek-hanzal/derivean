#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/CrustalMaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Intentional simplification (replaces full 3D non-Newtonian power-law Stokes plate rheology):
// Unified 2D spherical thin-viscous-sheet visco-plastic plate rheology (England & McKenzie 1982; Moresi & Solomatov
// 1998; Tackley 2000; Stadler et al. 2010; Mallard et al. 2016) solved self-consistently via warm-started Picard
// iterations: intact oceanic lithosphere has viscosity eta_plate = 2e23 Pa*s (rising 16x to ~3.2e24 Pa*s inside mature
// dry cratons via Lenardic et al. 2003), yielding continuously to eta_eff = (1/eta_visc + 2*eps_dot/sigma_y(D))^-1 down
// to the resolution-invariant 1D Reuss plate-boundary shear-zone floor (W_sz = 22 km, eta_sz = 1e19 Pa*s; Bercovici &
// Ricard 2012, 2014; ~3,930x effective contrast at L6 so faults slipping at 10-15 cm/yr transmit < 4.5 MPa, keeping
// mature lithospheric plate interiors genuinely rigid below intact yield ~14-16 MPa).
inline constexpr double intactLithosphereViscosityPascalSeconds = 2.0e23;
inline constexpr double faultShearZoneWidthMeters = 22'000.0;
inline constexpr double faultShearZoneViscosityPascalSeconds = 1.0e19;

[[nodiscard]] inline double computeEdgeFaultViscosityRatio(double edgeCenterDistanceMeters) noexcept {
    const double clampedDistance = std::max(edgeCenterDistanceMeters, 1.0);
    const double shearZoneWidth = std::min(faultShearZoneWidthMeters, clampedDistance);
    const double intactWidth = std::max(0.0, clampedDistance - shearZoneWidth);
    const double viscosityContrast = intactLithosphereViscosityPascalSeconds / faultShearZoneViscosityPascalSeconds;
    return std::clamp(clampedDistance / (shearZoneWidth * viscosityContrast + intactWidth),
                      faultShearZoneViscosityPascalSeconds / intactLithosphereViscosityPascalSeconds, 1.0);
}

// Subduction slab-pull and gentle overriding-plate trench-rollback suction (Turcotte & Schubert 2014 Eq. 6.378;
// Forsyth & Uyeda 1975; Conrad & Lithgow-Bertelloni 2002, 2004 JGR 109 B10407; Buffett & Rowley 2006; Cloos 1993;
// Ito & Kennedy 1971): 8% net horizontal surface transmission of raw 500 km slab negative buoyancy (~1.5-2.0e12 N/m
// on mature oceanic plates, driving ~3-7 cm/yr without exceeding mature plate yield strength), with oceanic
// eclogitization onset at 18 km (half-width 10 km) so young < 22 km ridges stay strictly positively buoyant.
inline constexpr double referenceSubductedSlabLengthMeters = 500'000.0;
inline constexpr double slabPullTransmissionEfficiency = 0.08;
// Effective-channel Stokes slab-hinge viscous drag fraction (50% of Ra^(2/3)-scaled upper-mantle channel Stokes drag):
// resists runaway Archean/Proterozoic subduction speeds while keeping mature terrestrial trenches at ~4-8 cm/yr.
inline constexpr double residualSlabHingeStabilityDragFactor = 0.50;
inline constexpr double slabSuctionToSlabPullRatio = 0.22;
inline constexpr double overridingLidBaseSlabSuctionCouplingFraction = 0.50;
inline constexpr double minimumOverridingLidThicknessForSuctionMeters = 15'000.0;
inline constexpr double matureOverridingLidThicknessForSuctionMeters = 45'000.0;
inline constexpr double eclogitizationMaturityLithosphereScaleMeters = 18'000.0;
inline constexpr double eclogitizationMaturityTransitionWidthMeters = 10'000.0;
inline constexpr double oceanicBathymetryContrastScaleMeters = 250.0;
inline constexpr double mantleConvergenceSymmetryVelocityMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;
inline constexpr double slabPullConvergenceReferenceVelocityMetersPerSecond = 0.002 / chronology::secondsPerJulianYear;

// Equilibrium mid-ocean ridge decompression basalt thickness (White, McKenzie & O'Nions 1992; docs/credits.md)
// and smooth rifting emplacement timescale (~1 Myr ridge magmatism).
inline constexpr double equilibriumRidgeBasaltThicknessMeters = planetColumns::initialPrimordialBasaltThicknessMeters;
inline constexpr double ridgeDecompressionEmplacementTimescaleSeconds = 1.0e6 * chronology::secondsPerJulianYear;
inline constexpr double youngRidgeLithosphereThicknessMeters = 6'000.0;

// Subduction recycling, lower-crustal eclogite delamination, and arc felsic differentiation (Rapp & Watson 1995;
// Moyen & Martin 2012; Ito & Kennedy 1971; Stern 2002 Sec. 6; Stern & Scholl 2010; Jagoutz & Kelemen 2015; Profeta et
// al. 2015 Fig. 1; Ryan 1987; Kay & Kay 1993; Houseman & Molnar 1997; Krystopowicz & Currie 2013): excess thickened
// mafic crust (> 9-11 km) recycles rapidly (4 Myr) along damaged convergent boundaries (brittleDamage >= 0.25) and
// a model deep-Moho ramp (24-34 km total crust, ~0.68-0.95 GPa, bridging shallow plateaus into the Rapp & Watson 1995
// 8-32 kbar metabasalt dehydration-melting and >= 12 kbar garnet/eclogitic restite regime) while relaxing 4x slower
// (tau / 0.25 = 16 Myr) in intact shallow plate interiors so drifting hotspot chains persist across basins without
// spawning spurious arc felsic differentiation. Model overriding-plate magmatic felsic ceilings saturate
// hydrostatically with lateral continental backstop confinement: 20 km unconfined to 36 km continent-backed felsic
// (Stern 2002 Sec. 6; Profeta et al. 2015 Fig. 1 Andean Moho-depth arc trends); higher collisional roots delaminate
// nonlinearly above 60 km (12 km scale; Kay & Kay 1993; Houseman & Molnar 1997) so 4-6 km alpine/Andean ranges live.
inline constexpr double subductionRecyclingBasaltThresholdMeters = 9'000.0;
inline constexpr double lowerCrustEclogiteAnatexisBasaltThresholdMeters = 11'000.0;
inline constexpr double lowerCrustDelaminationFelsicThresholdMeters = 60'000.0;
inline constexpr double lowerCrustDelaminationNonlinearExcessScaleMeters = 12'000.0;
inline constexpr double subductionRecyclingTimescaleSeconds = 4.0e6 * chronology::secondsPerJulianYear;
inline constexpr double subductionArcFelsicConversionFraction = 0.095;
inline constexpr double unconfinedMagmaticFelsicCeilingMeters = 20'000.0;
inline constexpr double confinedMagmaticFelsicCeilingMeters = 36'000.0;
inline constexpr double intactInteriorCrustRecyclingMobility = 0.25;
inline constexpr double recyclingBoundaryDamageScale = 0.25;
inline constexpr double deepMohoEclogiteTotalCrustThresholdMeters = 24'000.0;
inline constexpr double deepMohoEclogiteTotalCrustRampMeters = 10'000.0;

// Anhydrous peridotite adiabatic decompression melting beneath buoyant mantle upwellings and thinned rifts (White &
// McKenzie 1995, JGR 100(B9):17543-17585; McKenzie & Bickle 1988, J. Petrol. 29:625-679; Katz, Spiegelman & Langmuir
// 2003 Table 2 via catalog forsteriteEquationOfState; Stolper, Walker, Hager & Hays 1981 3.5 GPa basalt-melt neutral
// buoyancy; Detrick & Crough 1978; Watts 2001): integrated directly over the super-solidus upwelling interval
// [H_lid, z_sol] up to 3.5 GPa with clinopyroxene-out basaltic fertility limit F <= 0.22, strictly zero when
// sub-solidus, partitioned 35% Moho underplating / 65% surface flexural load with semigroup-invariant lid thinning.
inline constexpr double decompressionMeltMaximumPressurePascals = 3.5e9;
inline constexpr double maximumMantleBasaltMeltFertilityFraction = 0.22;
inline constexpr double maximumDecompressionMeltExcessThicknessMeters = 35'000.0;
inline constexpr double decompressionMeltEmplacementTimescaleSeconds = 15.0e6 * chronology::secondsPerJulianYear;
inline constexpr double decompressionMeltUnderplateFraction = 0.35;
// Extrusive surface volcanic edifice fractions (Crisp 1984 JVGR 20:177-211; White et al. 2006): continental/arc
// plutonic:volcanic ratio ~5:1-10:1 yields 0.15 extrusive stratovolcano contribution for subduction arcs (deep-Moho
// lower-crustal anatexis is plutonic batholith -> 0.0), while plume decompression basalt erupts 0.35 as surface
// shields.
inline constexpr double decompressionMeltExtrusiveEdificeFraction = 0.35;
inline constexpr double subductionArcExtrusiveEdificeFraction = 0.15;
inline constexpr double decompressionMeltLithosphereThinningFloorMeters = 25'000.0;
inline constexpr double decompressionMeltLithosphereRejuvenationScaleMeters = 20'000.0;
inline constexpr double decompressionMeltKeelRejuvenationScaleMeters = 45'000.0;
inline constexpr double decompressionAmbientReferenceFelsicScaleMeters = 5'000.0;
// Model separation threshold for passive ambient upper-mantle convective scatter (+25 K within the ~250 K global
// ridge temperature variability of Dalton, Langmuir & Gale 2014 and Farnetani 1997): prevents mild background
// convection cells from triggering intraplate oceanic plateau volcanism while keeping genuine buoyant plumes active.
inline constexpr double decompressionMeltAmbientScatterBandKelvin = 25.0;

// Hot early-Archean plume / oceanic-plateau TTG proto-craton nucleation (Bedard 2006; Condie 2005; Moyen & Martin
// 2012): active strictly during the hot Archean (T_m > 1810 K) over buoyant upwellings (T_m - T_mean > 25 K) and
// sharp fractal peaks (lithosphereFabric > 0.40), seeding compact irregular proto-craton terranes conservatively from
// mantle mass without sealing rifting plumes or growing smooth Proterozoic plateau balloons.
inline constexpr double archeanTtgMinimumMantleTemperatureKelvin = 1810.0;
inline constexpr double archeanTtgTemperatureRampKelvin = 50.0;
inline constexpr double archeanTtgPlumeExcessThresholdKelvin = 25.0;
inline constexpr double archeanTtgPlumeExcessRampKelvin = 30.0;
inline constexpr double archeanTtgFabricThreshold = 0.40;
inline constexpr double archeanTtgFabricRamp = 0.16;
inline constexpr double archeanTtgBasaltPrecursorSaturationMeters = 6'000.0;
inline constexpr double archeanTtgTargetThicknessMeters = 18'000.0;
inline constexpr double archeanTtgDifferentiationTimescaleSeconds = 180.0e6 * chronology::secondsPerJulianYear;

// Bourdin-Francfort-Marigo (2000, 2008) AT1 phase-field plate-boundary regularization length l_0 = 90 km: distributes
// flexural trench/orogen damage transitions smoothly across ~150-220 km boundary belts (~1-2 L6 cells, matching
// terrestrial plate-boundary widths) without triggering sideways viscous halo broadening or 1-pixel knife cliffs.
inline constexpr double plateBoundaryPhaseFieldWidthMeters = planetColumns::plateBoundaryPhaseFieldWidthMeters;

// Lower-crustal ductile gravitational spreading of hot thickened felsic orogens (Bird 1991; McKenzie et al. 2000;
// Molnar & Lyon-Caen 1988; Gleason & Tullis 1995; Jaupart & Mareschal 2003): climate-coupled fluvial, glacial, and
// coastal erosion is owned exclusively by @simulation/src/column-erosion (continentalDenudationDiffusivity == 0.0 and
// trappedBasinConfinementFloor == 0.0 prevent double-counted isotropic smoothing and felsic leakage into bays or
// rifts).
inline constexpr double lowerCrustContinentalConfinementScaleMeters = 5'000.0;
inline constexpr double continentalPlatformBaseThicknessMeters = 27'000.0;
inline constexpr double trappedBasinNeighborFelsicThresholdMeters = 12'000.0;
inline constexpr std::uint8_t trappedBasinMaximumOpenNeighbors = 1U;
inline constexpr double trappedBasinConfinementFloor = 0.0;
inline constexpr double continentalDenudationDiffusivitySquareMetersPerSecond = 0.0;
inline constexpr double lowerCrustReferenceViscosityPascalSeconds =
    thermodynamics::felsicEquationOfState.solidReferenceViscosityPascalSeconds;
inline constexpr double lowerCrustReferenceTemperatureKelvin =
    thermodynamics::felsicEquationOfState.solidReferenceTemperatureKelvin;
inline constexpr double lowerCrustActivationEnergyJoulesPerMole =
    thermodynamics::felsicEquationOfState.solidActivationEnergyJoulesPerMole;
inline constexpr double minimumLowerCrustViscosityPascalSeconds = 1.0e19;
inline constexpr double maximumLowerCrustViscosityPascalSeconds = 1.0e25;

// Depleted cratonic mantle keel formation beneath hot Archean high-degree melting terranes (Jordan 1978 Isopycnic
// Hypothesis; Schutt & Lesher 2006; Lee, Luffi & Chin 2011): ~4x felsic crust thickness (up to 200 km depleted
// sub-Moho harzburgite root inside the 250 km unified thermal lithosphere) gated smoothly across mantle potential
// temperature [1720 K, 1850 K] so modern cool Phanerozoic subduction arcs (~1600 K) stay thin and deformable while hot
// Archean differentiation builds genuine cratonic roots.
inline constexpr double cratonicKeelPerFelsicThicknessRatio = 4.0;
inline constexpr double maximumCratonicKeelThicknessMeters = 200'000.0;
inline constexpr double cratonicKeelFormationMinimumMantleTemperatureKelvin = 1720.0;
inline constexpr double cratonicKeelFormationFullMantleTemperatureKelvin = 1850.0;

// Smooth cratonic block stiffening (Lenardic, Moresi & Muhlhaus 2003, JGR 108, 2303: cold dry cratonic blocks are
// ~11x more viscous than ambient oceanic lithosphere, preventing viscous spiral coffee-swirling so mature continents
// drift as coherent rigid puzzle blocks while splitting cleanly along hot plumes and localized sutures).
inline constexpr double cratonicViscosityStiffeningFactor = 16.0;
inline constexpr double cratonicKeelStiffeningScaleMeters = planetColumns::cratonicKeelStiffeningScaleMeters;
inline constexpr double cratonicFelsicStiffeningScaleMeters = 20'000.0;

// Shared mature cratonic viscosity stiffening factor (Lenardic, Moresi & Muhlhaus 2003) used consistently by both the
// thin-viscous-sheet plate velocity solver and tectonic intact-stress evaluation.
[[nodiscard]] inline double computeCratonViscosityFactor(double meanKeelMeters, double meanFelsicMeters) noexcept {
    const double keelRatio = meanKeelMeters / cratonicKeelStiffeningScaleMeters;
    const double keelStiffnessFraction = (keelRatio * keelRatio) / (1.0 + keelRatio * keelRatio);
    const double felsicRatio = meanFelsicMeters / cratonicFelsicStiffeningScaleMeters;
    const double felsicFourth = (felsicRatio * felsicRatio) * (felsicRatio * felsicRatio);
    const double felsicStiffnessFraction = felsicFourth / (1.0 + felsicFourth);
    return 1.0 + cratonicViscosityStiffeningFactor * std::max(keelStiffnessFraction, felsicStiffnessFraction);
}

// Unified visco-plastic tectonic yield & advected strain-weakening damage (Tackley 2000 Parts 1 & 2; Moresi &
// Solomatov 1998; Mallard et al. 2016; Lavier, Buck & Poliakov 2000; Bercovici & Ricard 2014; Lenardic et al. 2003):
//   sigma_y,intact = (sigma_0 + sigma_sat * P_b / (P_b + P_sat)) * fractalFabric * (1 + cratonBonus * f_keel^2)
//   sigma_y(D)     = sigma_y,intact * (1 - damageYieldWeakeningFraction * D)
//   eta_eff        = max(eta_fault_floor, (1 / eta_visc + 2 * eps_dot / sigma_y(D))^-1)
// Solved self-consistently in warm-started Picard iterations; advected plastic damage D grows with mesh-independent
// fault plastic slip rate v_slip = eps_dot_plastic * d_e normalized by physical weakening offset L_weak = 48 km
// (canceling edge center distance d_e identically across L4..L7) and anneals thermally via Bercovici & Ricard (2014).
inline constexpr std::uint32_t viscoPlasticPicardIterationCount = 24U;
inline constexpr double tectonicEffectiveYieldCohesionPascals = 1.9e6;
inline constexpr double tectonicEffectiveYieldSaturationPascals = 19.0e6;
inline constexpr double tectonicEffectiveYieldOverburdenScalePascals = 300.0e6;
inline constexpr double cratonicYieldStiffeningFactor = 3.0;
inline constexpr double cratonicSutureKeelScaleMeters = 40'000.0;
// Plume thermal/magma-assisted rifting (Buck 2004, 2006; Buiter & Torsvik 2014) and overriding subduction back-arc
// softening: cold craton interiors remain rigid while hot plume cores (+80..+200 K) weaken cratonic stiffening by up
// to 55% with up to 25% Buck dike-assisted yield reduction, and active subduction back-arcs soften margins by 30%.
inline constexpr double plumeThermalWeakeningStartExcessKelvin = 80.0;
inline constexpr double plumeThermalWeakeningFullExcessKelvin = 200.0;
inline constexpr double plumeCratonStiffeningWeakeningFraction = 0.55;
inline constexpr double plumeMagmaAssistedYieldReductionFraction = 0.25;
inline constexpr double backArcCratonStiffeningWeakeningFraction = 0.30;
// Dry-vs-wet planetary hydrothermal fault-zone yield stiffening (Tackley 2000; Kohlstedt, Evans & Mackwell 1995;
// Sandwell & Schubert 1992): desiccated, frozen (< 253.15 K), or supercritical (> 647.096 K) planets raise effective
// Byerlee yield by up to 3.5x via planetColumns::computePlanetarySurfaceHydrationFraction.
inline constexpr double dryLithosphereYieldStiffeningFactor = 2.5;
inline constexpr double fractalFabricYieldStrengthAmplitude = 0.35;
inline constexpr double damageYieldWeakeningFraction = 0.85;
inline constexpr double damageLocalizationSlipLengthMeters = 48'000.0;
inline constexpr double cratonicSutureHealingTimescaleSeconds = 300.0e6 * chronology::secondsPerJulianYear;
// Shallow hot asthenosphere strictly beneath thin young mid-ocean ridges (unified thermal lid H_L < 24 km, smoothly
// ramped over 14 km) shifts the brittle shear-zone root temperature by up to 25% of (T_mantle - T_root,baseline) so
// newly accreted oceanic ridge flanks anneal rapidly into rigid plates without altering >= 24 km early oceans, slabs,
// or cratons.
inline constexpr double hotRidgeAnnealingThermalLidCutoffMeters = 24'000.0;
inline constexpr double hotRidgeAnnealingThermalLidTransitionWidthMeters = 14'000.0;
inline constexpr double hotRidgeAnnealingRootTemperatureWeight = 0.25;
// Half-saturation excess-crust thickness [m] and bounded subcycle horizon gating L-stable Kaus, Muhlhaus & May (2010)
// theta = 1.0 free-surface GPE stabilization across thickened arcs, plateaus, and orogens while leaving normal <= 7 km
// oceanic trenches and strike-slip transform faults unglued.
inline constexpr double gpeStabilizationExcessCrustHalfScaleMeters = 2'000.0;
inline constexpr double maximumKausStabilizationDurationSeconds = 2.0e6 * chronology::secondsPerJulianYear;
inline constexpr double convergentThickenedFaultStabilizationFloor = 0.20;
inline constexpr double convergentThickeningVelocityRampMetersPerSecond = 1.0e-13;
// Sub-geological quasi-static secular plate-flow horizon (10 yr << ~210 kyr lithospheric Maxwell time eta_plate/mu,
// Turcotte & Schubert 2014 Ch. 7; Watts 2001): covers Day-Time / sub-decadal steps (seconds to years) where committed
// secular velocities, strain rates, and active slab-pull tractions remain physically constant over dt and integrate
// O(dt) damage/advection/differentiation without Kaus stabilization collapse or inexact Picard solver jitter, whereas
// Deep-Time steps (>= 10 kyr..1 Myr) always execute full coupled Picard velocity solves.
inline constexpr double quasiStaticSecularPlateVelocityThresholdSeconds = 10.0 * chronology::secondsPerJulianYear;

// Numerical CFL overflow guard only (must never activate on physical terrestrial runs, where v_p ~ 1-12 cm/yr).
inline constexpr double maximumNumericalPlateSpeedMetersPerSecond = 0.50 / chronology::secondsPerJulianYear;

// Matrix-free two-level rigid-plate-preconditioned PCG & conservative van Leer MC TVD crustal advection CFL parameters.
inline constexpr std::uint32_t maximumPlateVelocitySolverIterations = 400U;
inline constexpr double plateVelocitySolverRelativeTolerance = 2.0e-4;
inline constexpr double crustalAdvectionCflNumber = 0.22;
inline constexpr std::uint32_t maximumCrustalAdvectionSubsteps = 256U;

[[nodiscard]] inline double computeLowerCrustFelsicViscosityPascalSeconds(double mohoTemperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    const double clampedTemperature = std::max(mohoTemperatureKelvin, 300.0);
    const double exponent = std::clamp((lowerCrustActivationEnergyJoulesPerMole / gasConstant) *
                                           ((1.0 / clampedTemperature) - (1.0 / lowerCrustReferenceTemperatureKelvin)),
                                       -14.0, 14.0);
    return std::clamp(lowerCrustReferenceViscosityPascalSeconds * std::exp(exponent),
                      minimumLowerCrustViscosityPascalSeconds, maximumLowerCrustViscosityPascalSeconds);
}

} // namespace derivean::simulation::columnTectonics
