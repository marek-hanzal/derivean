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
// 2D thin-viscous-sheet plate velocity balance (England & McKenzie 1982; Tackley 2000; Mallard et al. 2016)
// where cold intact oceanic lithosphere has effective viscosity eta_plate = 1e23 Pa*s (rising up to 1.9e24 Pa*s in
// mature cold dry cratons via Lenardic et al. 2003) and AT1 fractured plate-boundary shear zones (physical width W_sz =
// 22 km, shear-zone viscosity eta_sz = 1e20 Pa*s; Bercovici & Ricard 2012, 2014) combine in 1D Reuss series across each
// Voronoi edge of spacing d_e so fault drag force per unit slip jump stays strictly resolution-independent across
// L4..L7 (~1e21 Pa*s effective edge viscosity at L5 224 km, ~5e20 Pa*s at L6 112 km).
inline constexpr double intactLithosphereViscosityPascalSeconds = 1.0e23;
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
// min(500 km, 0.20 * D_mantle), paired with mature-continent-gated overriding-plate trench-rollback slab suction (25%
// of slab pull, smoothly coupled to buoyant continental lithosphere with H_f scale 18 km per Conrad &
// Lithgow-Bertelloni 2004), pulling overriding continents trenchward during supercontinent breakup instead of
// bulldozing them inward.
inline constexpr double referenceSubductedSlabLengthMeters = 500'000.0;
inline constexpr double slabPullTransmissionEfficiency = 0.11;
inline constexpr double slabSuctionToSlabPullRatio = 0.25;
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

// Lower-crustal ductile gravitational spreading of hot thickened felsic orogens (Bird 1991; McKenzie et al. 2000;
// Molnar & Lyon-Caen 1988; Gleason & Tullis 1995; Jaupart & Mareschal 2003): analytic exponential-viscosity Poiseuille
// channel flow q = -(2 * Delta_rho_eff * g * h_e^3 / eta_lc(T_Moho)) * grad(H_excess) using the Arrhenian e-folding
// channel depth h_e = R * T_Moho^2 / (Q * dT/dz), credited felsicEquationOfState rheology (5e19 Pa*s at 1200 K,
// Q = 223 kJ/mol), and local Molnar & Lyon-Caen integrated Byerlee brittle support F_support (zero fixed km cutoff).
inline constexpr double lowerCrustContinentalConfinementScaleMeters = 8'000.0;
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
// ~15-30x more viscous than ambient oceanic lithosphere, preventing viscous spiral hurricane swirling so mature
// continents drift as coherent rigid blocks while thermally softening over hot blanketing superplumes to split cleanly
// along narrow rifts).
inline constexpr double cratonicViscosityStiffeningFactor = 18.0;
inline constexpr double cratonicKeelStiffeningScaleMeters = 80'000.0;
inline constexpr double cratonicFelsicStiffeningScaleMeters = 26'000.0;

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
inline constexpr double cratonicPlumeThermalWeakeningScaleKelvin = 55.0;

// Numerical CFL overflow guard only (must never activate on physical terrestrial runs, where v_p ~ 1-12 cm/yr).
inline constexpr double maximumNumericalPlateSpeedMetersPerSecond = 0.50 / chronology::secondsPerJulianYear;

// Matrix-free plate-velocity solver & conservative Superbee TVD crustal advection CFL parameters (2*CFL = 0.44 < 0.45
// max-outflow bound so coastlines advect at full speed without flux clipping; 240 PCG iterations ensure convergence on
// high craton/asthenosphere viscosity contrasts).
inline constexpr std::uint32_t maximumPlateVelocitySolverIterations = 240U;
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
