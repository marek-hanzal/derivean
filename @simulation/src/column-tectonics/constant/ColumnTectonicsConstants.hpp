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
// where cold intact lithosphere has effective viscosity eta_plate = 1e23 Pa*s (governed by cold surface-to-BDT rock,
// independent of hot asthenospheric temperature swings) and AT1 fractured plate-boundary fault zones soften by 200x
// down to eta_fault = 5e20 Pa*s (consistent with Byerlee-yielding ~50 MPa fault strength at ~5e-14 s^-1 boundary strain
// rate over ~150 km cell spacing), keeping plate interiors coherent while localizing divergence/convergence onto
// faults.
inline constexpr double intactLithosphereViscosityPascalSeconds = 1.0e23;
inline constexpr double fracturedFaultViscosityRatio = 1.0e-2;

// Subduction slab-pull coupling scaling (Turcotte & Schubert 2014 Eq. 6.378; Forsyth & Uyeda 1975; Conrad &
// Lithgow-Bertelloni 2002): net surface transmission efficiency (~12% of raw upper-mantle slab negative buoyancy after
// bending and viscous mantle resistance) over effective slab length L_slab = min(500 km, 0.20 * D_mantle) ->
// ~1.0-1.5e12 N/m on Earth (comparable to mid-ocean ridge push without overspeeding small micro-plates).
inline constexpr double referenceSubductedSlabLengthMeters = 500'000.0;
inline constexpr double slabPullTransmissionEfficiency = 0.12;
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

// Lower-crustal ductile gravitational spreading of hot thickened felsic orogens (Bird 1991; McKenzie et al. 2000):
// Poiseuille channel flow q = -(Delta_rho_eff * g * H_f^3 / (12 * eta_lc(T_Moho))) * grad(H_f) with Arrhenian
// Moho-temperature wet-quartz/plagioclase viscosity (E_a = 240 kJ/mol, eta_ref = 5e19 Pa*s at 1050 K). Cold 30-35 km
// cratons (T_Moho ~ 700 K, eta_lc > 10^23 Pa*s) keep sharp continental margins for billions of years, whereas hot
// >45 km orogens (T_Moho > 1050 K, eta_lc ~ 10^19-10^20 Pa*s) smoothly relax into ~40-55 km Tibetan plateaus.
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

// Mechanical damage maintenance along actively deforming plate boundaries (Bercovici & Ricard 2012, 2014).
inline constexpr double activeBoundaryDamageReferenceStrainRatePerSecond = 3.0e-16;
inline constexpr double activeBoundaryDamageMaintenanceTimescaleSeconds = 15.0e6 * chronology::secondsPerJulianYear;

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
