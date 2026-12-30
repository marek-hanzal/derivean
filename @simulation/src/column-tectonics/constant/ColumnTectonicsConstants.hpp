#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "column-tectonics/constant/ColumnTectonicsMagmatismConstants.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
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

// Subduction slab-pull, trench-rollback suction, and viscous Stokes + slab-bending resistance (Turcotte & Schubert
// 2014 Eq. 6.378; Forsyth & Uyeda 1975; Conrad & Hager 1999; Conrad & Lithgow-Bertelloni 2002, 2004; Buffett 2006;
// Buffett & Becker 2012; Cloos 1993; Ito & Kennedy 1971): 8% net horizontal transmission of 500 km slab negative
// buoyancy balanced by channel Stokes drag and hinge bending (2/3) * eta_bend * (H_L / R_bend)^3 * W_trench.
inline constexpr double referenceSubductedSlabLengthMeters = 500'000.0;
inline constexpr double slabPullTransmissionEfficiency = 0.08;
inline constexpr double residualSlabHingeStabilityDragFactor = 0.50;
inline constexpr double slabBendingEffectiveViscosityPascalSeconds = 4.0e22;
inline constexpr double slabBendingRadiusOfCurvatureMeters = 220'000.0;
inline constexpr double slabSuctionToSlabPullRatio = 0.22;
inline constexpr double overridingLidBaseSlabSuctionCouplingFraction = 0.50;
inline constexpr double minimumOverridingLidThicknessForSuctionMeters = 15'000.0;
inline constexpr double matureOverridingLidThicknessForSuctionMeters = 45'000.0;
inline constexpr double eclogitizationMaturityLithosphereScaleMeters = 18'000.0;
inline constexpr double eclogitizationMaturityTransitionWidthMeters = 10'000.0;
// Smooth P-T gabbro -> garnet-granulite -> dense eclogite stability window (Hacker, Abers & Peacock 2003, JGR
// 108(B1):2029, DOI 10.1029/2001JB001127; Ito & Kennedy 1971; Cloos 1993): replaces the discontinuous min(h_b, 7 km)
// truncation with depth-integrated lithostatic + mature-slab-descent pressure across [1.30, 1.85] GPa.
inline constexpr double eclogiteTransitionOnsetPressurePascals = 1.30e9;
inline constexpr double eclogiteTransitionFullPressurePascals =
    thermodynamics::basaltEquationOfState.metamorphicTransitionPressurePascals;
inline constexpr double matureSlabDescentReferenceDepthMeters = 62'000.0;
// Cloos (1993, GSA Bull. 105:715-737, Table 1 & Fig. 12): thinned/stretched continental margins and oceanic micro-arcs
// carrying <= 8 km buoyant felsic crust (~15 km total crust over 7 km MORB) remain subductable once mafic crust
// eclogitizes during slab descent (offscraping buoyant felsic onto the overriding plate), whereas >= 12 km continents
// remain positively buoyant and arrest subduction.
inline constexpr double slabDescentFelsicBuoyancyScaleMeters = 8'000.0;
inline constexpr double oceanicBathymetryContrastScaleMeters = 250.0;
inline constexpr double mantleConvergenceSymmetryVelocityMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;
// Stern (2004, EPSL 226:275-292), Cloetingh, Wortel & Vlaar (1989, PAGEOPH 129:7-25), and Mueller & Phillips (1991,
// JGR 96:651-665) subduction-initiation activation barrier: intact Atlantic-style passive continental margins resist
// spontaneous 360-degree ring subduction until induced plate convergence ruptures a through-going localized megathrust.
inline constexpr double slabPullConvergenceReferenceVelocityMetersPerSecond = 0.006 / chronology::secondsPerJulianYear;
inline constexpr double slabPullDamageInitiationThreshold = 0.12;
inline constexpr double slabPullDamageFullLocalizationThreshold = 0.46;
inline constexpr double slabPullYieldInitiationCouplingWeight = 0.75;
inline constexpr double slabPullMantleConvergenceNucleationWeight = 0.10;
inline constexpr double subductionSinkDamageOnsetThreshold = 0.10;
inline constexpr double subductionSinkDamageFullThreshold = 0.35;

// Bourdin-Francfort-Marigo (2000, 2008) AT1 phase-field plate-boundary regularization length l_0 = 90 km: distributes
// flexural trench/orogen damage transitions smoothly across ~150-220 km boundary belts (~1-2 L6 cells, matching
// terrestrial plate-boundary widths) without triggering sideways viscous halo broadening or 1-pixel knife cliffs.
inline constexpr double plateBoundaryPhaseFieldWidthMeters = planetColumns::plateBoundaryPhaseFieldWidthMeters;

// Lower-crustal ductile gravitational collapse of hot, overthickened felsic plateaus (Bird 1991; Clark & Royden 2000;
// McKenzie et al. 2000; Molnar & Lyon-Caen 1988; Rey, Vanderhaeghe & Teyssier 2001; Gleason & Tullis 1995; Burgmann &
// Dresen 2008; Christensen & Mooney 1995): channel flow activates strictly where layered crustal GPE exceeds full
// integrated continental lithospheric support (brittle upper crust + sub-Moho olivine lid) and confines flow within
// mature continental interiors above the quartz brittle-ductile transition (>= 10-16 km felsic), leaving normal
// 35-42 km continents, cold collisional sutures, and passive coastlines sharp without smearing felsic into ocean
// basins. Subaerial denudation and shelf clastic progradation belong strictly to directional fluvial, glacial, and
// coastal transport in @simulation/src/column-erosion (continentalDenudationDiffusivity == 0.0).
inline constexpr double lowerCrustContinentalMarginOnsetThicknessMeters = 10'000.0;
inline constexpr double lowerCrustContinentalMarginTransitionWidthMeters = 6'000.0;
inline constexpr double lowerCrustContinentalConfinementScaleMeters = 5'000.0;
inline constexpr double continentalPlatformBaseThicknessMeters = 27'000.0;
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

// Depleted cratonic mantle keel formation beneath hot Archean-to-Paleoproterozoic high-degree melting terranes
// (Jordan 1978, 1988 Isopycnic Hypothesis; Schutt & Lesher 2006; Lee 2003; Lee, Luffi & Chin 2011; Griffin et al.
// 2009; Herzberg, Condie & Korenaga 2010): ~5.5x felsic crust thickness (up to 200 km depleted sub-Moho harzburgite
// root inside the 250 km unified thermal lithosphere) gated smoothly across mantle potential temperature [1620 K,
// 1760 K] so cool modern Phanerozoic subduction arcs (<= 1600 K) grow zero cratonic keel while Archean and
// Proterozoic cratons stabilize 100-200 km roots.
inline constexpr double cratonicKeelPerFelsicThicknessRatio = 5.5;
inline constexpr double maximumCratonicKeelThicknessMeters = 200'000.0;
inline constexpr double cratonicKeelFormationMinimumMantleTemperatureKelvin = 1620.0;
inline constexpr double cratonicKeelFormationFullMantleTemperatureKelvin = 1760.0;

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
// Plume and sub-continental thermal-blanketing magma-assisted rifting (Coltice et al. 2007, Geology 35:391-394;
// Guillou & Jaupart 1995; Buck 2004, 2006; Buiter & Torsvik 2014) and overriding subduction back-arc softening: cold
// craton interiors remain rigid while warmed sub-continental mantle anomalies (+45..+135 K) weaken cratonic stiffening
// by up to 55% with up to 25% Buck dike-assisted yield reduction, and active subduction back-arcs soften margins by
// 30%.
inline constexpr double plumeThermalWeakeningStartExcessKelvin = 45.0;
inline constexpr double plumeThermalWeakeningFullExcessKelvin = 135.0;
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
// Smooth conductive-to-ductile thin-lid shear-zone root annealing (Bercovici & Ricard 2012, 2014; Foley & Bercovici
// 2014, EPSL 390:294-305): mature >= 28 km plates anchor the brittle-mylonitic shear-zone root at the 873.0 K olivine
// brittle-ductile transition (~105-420 Myr Zener-pinned boundary inheritance), while thin thermal lids (unified H_L <
// 28 km, smoothly ramped across [10, 28] km) couple smoothly toward convective asthenosphere temperatures so young
// ridge flanks and thin Archean lids anneal diffuse background damage while active localized boundaries remain weak.
inline constexpr double hotRidgeAnnealingThermalLidCutoffMeters = 28'000.0;
inline constexpr double hotRidgeAnnealingThermalLidTransitionWidthMeters = 18'000.0;
inline constexpr double hotRidgeAnnealingRootTemperatureWeight = 0.35;
inline constexpr double myloniteLocalizationDamageOnset = 0.55;
inline constexpr double myloniteLocalizationDamageFull = 0.80;
inline constexpr double myloniteSustainingSlipOnsetMetersPerSecond = 0.015 / chronology::secondsPerJulianYear;
inline constexpr double myloniteSustainingSlipFullMetersPerSecond = 0.035 / chronology::secondsPerJulianYear;
// Half-saturation excess-crust thickness [m] and bounded subcycle horizon gating L-stable Kaus, Muhlhaus & May (2010)
// theta = 1.0 free-surface GPE stabilization across thickened arcs, plateaus, and orogens while leaving normal <= 7 km
// oceanic trenches and strike-slip transform faults unglued.
inline constexpr double gpeStabilizationExcessCrustHalfScaleMeters = 2'000.0;
inline constexpr double maximumKausStabilizationDurationSeconds = 2.0e6 * chronology::secondsPerJulianYear;
inline constexpr double convergentThickenedFaultStabilizationFloor = 0.20;
inline constexpr double convergentThickeningVelocityRampMetersPerSecond = 1.0e-13;
// Dimensionless unsupported crustal GPE contrast |Delta U_eff| / S_GPE over which ruptured thickened-crust edges ramp
// to full backward-Euler Kaus, Muhlhaus & May (2010) theta = 1.0 stabilization while uniform rifts stay unglued.
inline constexpr double unsupportedGravitationalPotentialEnergyCollapseStartRatio = 0.015;
inline constexpr double unsupportedGravitationalPotentialEnergyCollapseFullRatio = 0.08;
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

// Lower-crustal ductile silicate creep viscosity evaluated via shared Karato & Wu (1993) / Gleason & Tullis (1995) /
// Mackwell, Zimmerman & Kohlstedt (1998) solid creep laws (@simulation/src/rheology/fn/SolidCreepViscosity.cpp;
// docs/credits.md). Pure felsic columns evaluate felsic creep directly; mafic-underplated columns blend felsic and
// mafic lower-crustal log-viscosities by thickness fraction (Ji 2004; Burgmann & Dresen 2008; Rudnick & Gao 2003).
[[nodiscard]] inline double computeLowerCrustFelsicViscosityPascalSeconds(double mohoTemperatureKelvin,
                                                                          double mohoPressurePascals = 0.0) noexcept {
    const double clampedTemperature = std::max(mohoTemperatureKelvin, 300.0);
    const double creepViscosity = rheology::computePressureTemperatureCreepViscosityPascalSeconds(
        lowerCrustReferenceViscosityPascalSeconds, std::max(0.0, mohoPressurePascals), clampedTemperature,
        lowerCrustActivationEnergyJoulesPerMole,
        thermodynamics::felsicEquationOfState.activationVolumeCubicMetersPerMole, lowerCrustReferenceTemperatureKelvin,
        thermodynamics::felsicEquationOfState.solidReferencePressurePascals);
    return std::clamp(creepViscosity, minimumLowerCrustViscosityPascalSeconds, maximumLowerCrustViscosityPascalSeconds);
}

[[nodiscard]] inline double computeLowerCrustCompositeViscosityPascalSeconds(double mohoTemperatureKelvin,
                                                                             double mohoPressurePascals,
                                                                             double felsicThicknessMeters,
                                                                             double basaltThicknessMeters) noexcept {
    const double felsicViscosity =
        computeLowerCrustFelsicViscosityPascalSeconds(mohoTemperatureKelvin, mohoPressurePascals);
    if (!(basaltThicknessMeters > 0.0)) {
        return felsicViscosity;
    }
    const double clampedTemperature = std::max(mohoTemperatureKelvin, 300.0);
    const double clampedPressure = std::max(0.0, mohoPressurePascals);
    const double rawBasaltViscosity = rheology::computePressureTemperatureCreepViscosityPascalSeconds(
        thermodynamics::basaltEquationOfState.solidReferenceViscosityPascalSeconds, clampedPressure, clampedTemperature,
        thermodynamics::basaltEquationOfState.solidActivationEnergyJoulesPerMole,
        thermodynamics::basaltEquationOfState.activationVolumeCubicMetersPerMole,
        thermodynamics::basaltEquationOfState.solidReferenceTemperatureKelvin,
        thermodynamics::basaltEquationOfState.solidReferencePressurePascals);
    const double basaltViscosity = std::clamp(rawBasaltViscosity, minimumLowerCrustViscosityPascalSeconds,
                                              maximumLowerCrustViscosityPascalSeconds);
    const double clampedFelsic = std::max(0.0, felsicThicknessMeters);
    const double silicateTotal = clampedFelsic + basaltThicknessMeters;
    const double basaltFraction =
        silicateTotal > 0.0 ? std::clamp(basaltThicknessMeters / silicateTotal, 0.0, 1.0) : 0.0;
    const double compositeLogViscosity =
        (1.0 - basaltFraction) * std::log(felsicViscosity) + basaltFraction * std::log(basaltViscosity);
    return std::clamp(std::exp(compositeLogViscosity), minimumLowerCrustViscosityPascalSeconds,
                      maximumLowerCrustViscosityPascalSeconds);
}

} // namespace derivean::simulation::columnTectonics
