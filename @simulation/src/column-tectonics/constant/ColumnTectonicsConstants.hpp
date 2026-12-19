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
// where cold intact oceanic lithosphere has effective viscosity eta_plate = 1e23 Pa*s (rising up to 5e23 Pa*s in
// cold dry cratons via Lenardic et al. 2003) and AT1 fractured plate-boundary fault zones soften by 100x down to
// eta_fault = 1e21 Pa*s, keeping plate interiors rigid while allowing Earth-like 2-8 cm/yr plate speeds driven by
// eclogitized slab pull, ridge push, and mantle drag across 0 -> 4.568 Gyr.
inline constexpr double intactLithosphereViscosityPascalSeconds = 1.0e23;
inline constexpr double fracturedFaultViscosityRatio = 1.0e-2;

// Subduction slab-pull coupling scaling (Turcotte & Schubert 2014 Eq. 6.378; Forsyth & Uyeda 1975; Conrad &
// Lithgow-Bertelloni 2002; Cloos 1993; Ito & Kennedy 1971): net surface transmission efficiency (~8% of raw
// upper-mantle slab negative buoyancy after bending and viscous mantle resistance; Conrad & Lithgow-Bertelloni 2002
// report ~5-15% net surface transmission) over effective slab length L_slab = min(500 km, 0.20 * D_mantle) with
// smooth basalt->eclogite transformation above 25 km lithospheric maturity, yielding ~1.2-2.5e12 N/m on mature
// terrestrial oceanic trenches.
inline constexpr double referenceSubductedSlabLengthMeters = 500'000.0;
inline constexpr double slabPullTransmissionEfficiency = 0.07;
inline constexpr double eclogitizationMaturityLithosphereScaleMeters = 25'000.0;
inline constexpr double oceanicBathymetryContrastScaleMeters = 250.0;
inline constexpr double mantleConvergenceSymmetryVelocityMetersPerSecond = 0.02 / chronology::secondsPerJulianYear;

// Equilibrium mid-ocean ridge decompression basalt thickness (White, McKenzie & O'Nions 1992; docs/credits.md)
// and smooth rifting emplacement timescale (~1 Myr ridge magmatism).
inline constexpr double equilibriumRidgeBasaltThicknessMeters = planetColumns::initialPrimordialBasaltThicknessMeters;
inline constexpr double ridgeDecompressionEmplacementTimescaleSeconds = 1.0e6 * chronology::secondsPerJulianYear;
inline constexpr double youngRidgeLithosphereThicknessMeters = 6'000.0;

// Oceanic subduction recycling and arc felsic differentiation (Rapp & Watson 1995; Moyen & Martin 2012; Ito &
// Kennedy 1971): excess thickened oceanic basalt recycles into mantle over ~4 Myr while 25% of subducting mafic flux
// differentiates into buoyant felsic arc crust (within Rapp & Watson 25-35% TTG yield).
inline constexpr double subductionRecyclingBasaltThresholdMeters = 9'000.0;
inline constexpr double lowerCrustEclogiteAnatexisBasaltThresholdMeters = 16'000.0;
inline constexpr double subductionRecyclingTimescaleSeconds = 4.0e6 * chronology::secondsPerJulianYear;
inline constexpr double subductionArcFelsicConversionFraction = 0.25;
inline constexpr double maximumFelsicCrustThicknessMeters = 65'000.0;

// Lower-crustal ductile gravitational spreading of hot thickened felsic orogens (Bird 1991; McKenzie et al. 2000;
// Molnar & Lyon-Caen 1988; Jaupart & Mareschal 2003): Poiseuille channel flow
//   q = -(Delta_rho_eff * g * H_ductile^3 / (12 * eta_lc(T_Moho))) * grad(H_excess)
// where H_ductile = max(0, H_f - 15 km) is the ductile lower-crustal channel below the brittle upper crust,
// H_excess = max(0, H_f - 35 km) is the excess head above the Molnar & Lyon-Caen (1988) 35 km cratonic support limit,
// and T_Moho includes conductive lithospheric depth plus crustal radiogenic self-heating A_rad * H_f^2 / (2 * k_c)
// (A_rad = 0.8 uW/m^3 bulk continental crust, k_c = 2.5 W/(m*K), Jaupart & Mareschal 2003). Cold <=35 km cratons have
// H_excess = 0 and preserve razor-sharp coastlines for billions of years, while >45 km Himalayan/Tibetan orogens reach
// T_Moho ~ 1100-1250 K and relax smoothly into ~40-55 km plateaus instead of piling up to >100 km.
inline constexpr double lowerCrustPlateauThresholdMeters = 35'000.0;
inline constexpr double upperCrustBrittleLidThicknessMeters = 15'000.0;
inline constexpr double bulkContinentalRadiogenicHeatProductionWattsPerCubicMeter = 0.8e-6;
inline constexpr double continentalCrustThermalConductivityWattsPerMeterKelvin = 2.5;
inline constexpr double lowerCrustReferenceViscosityPascalSeconds = 5.0e19;
inline constexpr double lowerCrustReferenceTemperatureKelvin = 1050.0;
inline constexpr double lowerCrustActivationEnergyJoulesPerMole = 240'000.0;
inline constexpr double minimumLowerCrustViscosityPascalSeconds = 1.0e19;
inline constexpr double maximumLowerCrustViscosityPascalSeconds = 1.0e25;

// Depleted cratonic mantle keel formation beneath maturing felsic arcs (Jordan 1978 Isopycnic Hypothesis; Schutt &
// Lesher 2006): ~4x felsic crust thickness (up to 200 km cratonic tectosphere) so the 30 kg/m^3 harzburgite density
// deficit cancels oceanic thermal subsidence beneath mature 35-45 km continents, creating a sharp bimodal shelf step.
inline constexpr double cratonicKeelPerFelsicThicknessRatio = 4.0;
inline constexpr double maximumCratonicKeelThicknessMeters = 200'000.0;

// Smooth cratonic block stiffening (Lenardic, Moresi & Muhlhaus 2003): dry depleted cratonic tectospheres resist
// internal viscous distortion (up to +4x stiffer intact interior, scaling smoothly via H_keel / (H_keel + 60 km))
// so mature continents drift as coherent blocks with sharp margins instead of oozing flat.
inline constexpr double cratonicViscosityStiffeningFactor = 4.0;
inline constexpr double cratonicKeelStiffeningScaleMeters = 60'000.0;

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

// Mechanical damage maintenance along actively deforming plate boundaries vs. cold cratonic suturing (Bercovici &
// Ricard 2012, 2014; Lenardic, Moresi & Muhlhaus 2003):
// - activeBoundaryDamageReferenceStrainRatePerSecond = 3.0e-16 s^-1 (~0.2 cm/yr across 216 km) keeps active oceanic
//   ridges, trenches, and continental margins razor-sharp at D -> 0.999 from early spin-up through 4.568 Gyr.
// - cratonicSutureReferenceStrainRatePerSecond = 1.5e-15 s^-1 (~1.0 cm/yr across 216 km) and 40 Myr suture timescale
//   smoothly weld abandoned interior scars trapped inside cold drifting cratons (min(keel_i, keel_j) > 0) unless heated
//   by an active sub-continental Wilson-cycle plume.
inline constexpr double activeBoundaryDamageReferenceStrainRatePerSecond = 3.0e-16;
inline constexpr double activeBoundaryDamageMaintenanceTimescaleSeconds = 12.0e6 * chronology::secondsPerJulianYear;
inline constexpr double cratonicSutureReferenceStrainRatePerSecond = 1.5e-15;
inline constexpr double cratonicSutureHealingTimescaleSeconds = 40.0e6 * chronology::secondsPerJulianYear;
inline constexpr double cratonicSutureKeelScaleMeters = 40'000.0;
inline constexpr double cratonicPlumeThermalWeakeningScaleKelvin = 80.0;

// Numerical CFL overflow guard only (must never activate on physical terrestrial runs, where v_p ~ 1-12 cm/yr).
inline constexpr double maximumNumericalPlateSpeedMetersPerSecond = 0.50 / chronology::secondsPerJulianYear;

// Matrix-free plate-velocity solver & conservative crustal advection CFL parameters.
inline constexpr std::uint32_t maximumPlateVelocitySolverIterations = 80U;
inline constexpr double plateVelocitySolverRelativeTolerance = 2.0e-4;
inline constexpr double crustalAdvectionCflNumber = 0.35;
inline constexpr std::uint32_t maximumCrustalAdvectionSubsteps = 32U;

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
