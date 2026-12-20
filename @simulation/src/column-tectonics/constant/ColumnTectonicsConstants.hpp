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
// 2D thin-viscous-sheet plate velocity balance (England & McKenzie 1982; Tackley 2000; Stadler et al. 2010; Mallard
// et al. 2016) where cold intact oceanic lithosphere has effective viscosity eta_plate = 4e23 Pa*s (rising up to
// ~6.8e24 Pa*s in mature dry cratons via Lenardic et al. 2003 so plates and continents rotate as quasi-rigid caps with
// minimal internal distortion) and AT1 fractured plate-boundary shear zones (physical width W_sz = 22 km, shear-zone
// viscosity eta_sz = 1e20 Pa*s; Bercovici & Ricard 2012, 2014) combine in 1D Reuss series across each Voronoi edge of
// spacing d_e so fault drag force per unit slip jump stays strictly resolution-independent across L4..L7.
inline constexpr double intactLithosphereViscosityPascalSeconds = 4.0e23;
inline constexpr double referenceShearZoneDissipationViscosityPascalSeconds = 1.0e23;
inline constexpr double faultShearZoneWidthMeters = 22'000.0;
inline constexpr double faultShearZoneViscosityPascalSeconds = 1.0e20;
inline constexpr double fracturedFaultViscosityRatio = 1.0e-2;

[[nodiscard]] inline double computeEdgeFaultViscosityRatio(double edgeCenterDistanceMeters) noexcept {
    const double clampedDistance = std::max(edgeCenterDistanceMeters, 1.0);
    const double shearZoneWidth = std::min(faultShearZoneWidthMeters, clampedDistance);
    const double intactWidth = std::max(0.0, clampedDistance - shearZoneWidth);
    const double viscosityContrast = intactLithosphereViscosityPascalSeconds / faultShearZoneViscosityPascalSeconds;
    return std::clamp(clampedDistance / (shearZoneWidth * viscosityContrast + intactWidth),
                      faultShearZoneViscosityPascalSeconds / intactLithosphereViscosityPascalSeconds, 1.0);
}

// Subduction slab-pull and overriding-plate slab-suction coupling (Turcotte & Schubert 2014 Eq. 6.378; Forsyth &
// Uyeda 1975; Conrad & Lithgow-Bertelloni 2002, 2004 JGR 109 B10407; Cloos 1993; Ito & Kennedy 1971): net surface
// transmission efficiency (11% of raw upper-mantle slab negative buoyancy) over effective slab length L_slab =
// min(500 km, 0.20 * D_mantle), paired with mature-continent-gated overriding-plate trench-rollback slab suction (35%
// of slab pull, smoothly coupled to buoyant continental lithosphere with H_f scale 18 km per Conrad &
// Lithgow-Bertelloni 2004), pulling overriding continents trenchward during supercontinent breakup instead of
// bulldozing them inward.
inline constexpr double referenceSubductedSlabLengthMeters = 500'000.0;
inline constexpr double slabPullTransmissionEfficiency = 0.11;
inline constexpr double slabSuctionToSlabPullRatio = 0.35;
inline constexpr double eclogitizationMaturityLithosphereScaleMeters = 25'000.0;
inline constexpr double oceanicBathymetryContrastScaleMeters = 250.0;
inline constexpr double mantleConvergenceSymmetryVelocityMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;
inline constexpr double slabPullConvergenceReferenceVelocityMetersPerSecond = 0.002 / chronology::secondsPerJulianYear;

// Equilibrium mid-ocean ridge decompression basalt thickness (White, McKenzie & O'Nions 1992; docs/credits.md)
// and smooth rifting emplacement timescale (~1 Myr ridge magmatism).
inline constexpr double equilibriumRidgeBasaltThicknessMeters = planetColumns::initialPrimordialBasaltThicknessMeters;
inline constexpr double ridgeDecompressionEmplacementTimescaleSeconds = 1.0e6 * chronology::secondsPerJulianYear;
inline constexpr double youngRidgeLithosphereThicknessMeters = 6'000.0;

// Oceanic subduction recycling and arc felsic differentiation (Rapp & Watson 1995; Moyen & Martin 2012; Ito &
// Kennedy 1971; Stern 2002; Stern & Scholl 2010): excess thickened oceanic basalt recycles into mantle over ~4 Myr
// while 19% of subducting mafic flux differentiates into buoyant felsic arc crust emplaced onto the overriding plate
// wedge at the physical slab-dehydration trench-arc offset d_arc ~ 140 km (z_melt ~ 110 km at ~38 deg dip).
inline constexpr double subductionRecyclingBasaltThresholdMeters = 9'000.0;
inline constexpr double lowerCrustEclogiteAnatexisBasaltThresholdMeters = 16'000.0;
inline constexpr double subductionRecyclingTimescaleSeconds = 4.0e6 * chronology::secondsPerJulianYear;
inline constexpr double subductionArcFelsicConversionFraction = 0.19;
inline constexpr double subductionVolcanicArcOffsetMeters = 140'000.0;
inline constexpr double maximumFelsicCrustThicknessMeters = 65'000.0;

// Bourdin-Francfort-Marigo (2000, 2008) AT1 phase-field plate-boundary regularization length l_0 = 90 km: distributes
// flexural trench/orogen damage transitions smoothly across ~150-220 km boundary belts (~1-2 L6 cells, matching
// terrestrial plate-boundary widths) without triggering sideways viscous halo broadening or 1-pixel knife cliffs.
inline constexpr double plateBoundaryPhaseFieldWidthMeters = 90'000.0;

// Lower-crustal ductile gravitational spreading of hot thickened felsic orogens (Bird 1991; McKenzie et al. 2000;
// Molnar & Lyon-Caen 1988; Gleason & Tullis 1995; Jaupart & Mareschal 2003) paired with mass-conserving subaerial
// base-level denudation & intermontane basin fill (Culling 1960; Ahnert 1970; Flemings & Jordan 1989; Montgomery &
// Brandon 2002; Christensen & Mooney 1995): dead mountain belts above the ~32 km cratonic shield freeboard (25 km
// felsic + 7 km lower basalt) erode into adjacent continental basins and shelves without leaking across bare 0 km
// abyssal ocean margins, building flat bimodal shields while active convergent orogens continue towering to +4..+7 km.
inline constexpr double lowerCrustContinentalConfinementScaleMeters = 4'000.0;
inline constexpr double continentalPlatformBaseThicknessMeters = 25'000.0;
inline constexpr double continentalDenudationDiffusivitySquareMetersPerSecond = 1.4e-5;
inline constexpr double bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter = 0.8e-6;
inline constexpr double continentalCrustThermalConductivityWattsPerMeterKelvin = 2.5;
inline constexpr double lowerCrustReferenceViscosityPascalSeconds =
    thermodynamics::felsicEquationOfState.solidReferenceViscosityPascalSeconds;
inline constexpr double lowerCrustReferenceTemperatureKelvin =
    thermodynamics::felsicEquationOfState.solidReferenceTemperatureKelvin;
inline constexpr double lowerCrustActivationEnergyJoulesPerMole =
    thermodynamics::felsicEquationOfState.solidActivationEnergyJoulesPerMole;
inline constexpr double minimumLowerCrustViscosityPascalSeconds = 1.0e19;
inline constexpr double maximumLowerCrustViscosityPascalSeconds = 1.0e25;

// Depleted cratonic mantle keel formation beneath maturing felsic arcs (Jordan 1978 Isopycnic Hypothesis; Schutt &
// Lesher 2006): ~4x felsic crust thickness (up to 200 km cratonic tectosphere) so the 30 kg/m^3 harzburgite density
// deficit cancels oceanic thermal subsidence beneath mature 35-45 km continents, creating a sharp bimodal shelf step.
inline constexpr double cratonicKeelPerFelsicThicknessRatio = 4.0;
inline constexpr double maximumCratonicKeelThicknessMeters = 200'000.0;

// Smooth cratonic block stiffening (Lenardic, Moresi & Muhlhaus 2003, JGR 108, 2303: cold dry cratonic blocks are
// ~15-30x more viscous than ambient oceanic lithosphere, preventing viscous spiral coffee-swirling so mature continents
// drift as coherent rigid puzzle blocks while splitting cleanly along localized rifts).
inline constexpr double cratonicViscosityStiffeningFactor = 16.0;
inline constexpr double cratonicKeelStiffeningScaleMeters = 60'000.0;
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

// Visco-plastic tectonic plate-boundary yield & nucleation (Tackley 2000; Mallard et al. 2016; Bercovici & Ricard
// 2014): Effective hydrated/serpentinized fault-zone yield stress saturates smoothly from shallow cohesion (15 MPa)
// toward Mallard et al. (2016, Nature) ~45 MPa terrestrial plate-tectonic fault-root limit via sigma_y = sigma_0 +
// sigma_sat * (P / (P + P_sat)) (30 MPa sat, P_sat = 300 MPa -> ~30 MPa over hot 20 km plumes, ~36-40 MPa across mature
// 35-55 km oceanic plates & margins, and 3x = ~110-120 MPa inside cold cratons via Lenardic et al. 2003), sustaining
// active mobile-lid plates all the way to 4.568 Gyr without freezing at 3-4 Gyr.
inline constexpr double tectonicEffectiveYieldCohesionPascals = 15.0e6;
inline constexpr double tectonicEffectiveYieldSaturationPascals = 30.0e6;
inline constexpr double tectonicEffectiveYieldOverburdenScalePascals = 300.0e6;
inline constexpr double tectonicDamageNucleationTimescaleSeconds = 12.0e6 * chronology::secondsPerJulianYear;

// Mechanical viscous-dissipation damage maintenance vs. cold cratonic suturing (Bercovici & Ricard 2012, 2014;
// Lenardic, Moresi & Muhlhaus 2003): drive rate scales directly with dimensionless shear-zone dissipation ratio
// Psi(D) / Psi_y = (eta_eff(D) / eta_intact) * (2 * eta_intact * eps_dot / sigma_y)^2 derived from local Byerlee
// yield stress sigma_y and intact viscosity (zero hardcoded strain-rate threshold), keeping active plate boundaries
// sharp while abandoned interior cracks and cold drifting cratonic sutures heal cleanly.
inline constexpr double activeBoundaryDamageMaintenanceTimescaleSeconds = 18.0e6 * chronology::secondsPerJulianYear;
inline constexpr double cratonicSutureHealingTimescaleSeconds = 40.0e6 * chronology::secondsPerJulianYear;
inline constexpr double cratonicSutureKeelScaleMeters = 40'000.0;
inline constexpr double cratonicPlumeThermalWeakeningScaleKelvin = 35.0;

// Numerical CFL overflow guard only (must never activate on physical terrestrial runs, where v_p ~ 1-12 cm/yr).
inline constexpr double maximumNumericalPlateSpeedMetersPerSecond = 0.50 / chronology::secondsPerJulianYear;

// Matrix-free two-level rigid-plate-preconditioned PCG & conservative Superbee TVD crustal advection CFL parameters.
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
