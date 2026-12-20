#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnMantle {

// Intentional simplification (replaces full 3D spherical Stokes-Boussinesq mantle convection solver):
// 2D upper-mantle poloidal Stokes channel flow (Hager & O'Connell 1981; Turcotte & Schubert 2014 Ch. 6 Eq. 6.302)
// over an effective convecting upper-mantle depth D_conv = min(670 km, 0.35 * mantleDepth), matching the 670 km
// upper/lower mantle transition zone on Earth while scaling cleanly to smaller planets.
inline constexpr double referenceUpperMantleConvectionDepthMeters = 670'000.0;
inline constexpr double maximumMantleDepthFractionForUpperChannel = 0.35;

// Closed-cell zero-net-flux overturning Stokes channel geometric denominator (Turcotte & Schubert 2014 Ch. 6;
// Hager & O'Connell 1981): solving eta * v''(z) = rho_m * g * alpha_V * (z - D/2) * grad(Phi) + B with no-slip lid
// v(0)=0, free-slip 670 km base v'(D)=0, and zero net horizontal mass flux integral_0^D v dz = 0 gives exact profile
// v(u) = (rho_m * g * alpha_V * D^3 / eta) * (u^3/6 - 5u^2/16 + u/8) * grad(Phi), with peak upper-channel velocity
// factor 1/69.8 (free-slip upper mean 1/38.4; effective upper-channel velocity factor 1/64 keeps present-day Earth
// mantle convection active at ~2-6 cm/yr across 0..4.568 Gyr).
inline constexpr double stokesChannelFlowGeometricFactor = 64.0;

// Whole-mantle Helmholtz buoyancy smoothing length ratio l_conv / D_mantle = 0.45 (~1,300 km on Earth; Hager &
// O'Connell 1981; Dziewonski et al. 2010): selects multi-cell whole-mantle spherical harmonic degrees l = 3..6
// (4-6 evolving Earth-scale mantle cells rather than a single static l = 2 tennis-ball seam) while suppressing l >= 9.
inline constexpr double wholeMantleSmoothingDepthRatio = 0.45;

// Low-viscosity asthenospheric channel thickness and viscosity ratio relative to bulk convecting upper mantle
// (Hager & O'Connell 1981; Richards et al. 2001: ~200 km asthenosphere ~0.1x bulk upper-mantle viscosity).
inline constexpr double asthenosphereChannelThicknessMeters = 200'000.0;
inline constexpr double asthenosphereViscosityRatio = 0.10;

// Physical viscosity bounds for upper-mantle (0-670 km) olivine creep (Hager & O'Connell 1981; Forte & Mitrovica 2001,
// Nature 410, 1049; Karato & Wu 1993; Korenaga 2006): the convecting upper mantle (0-670 km) is ~0.35x the bulk/lower-
// mantle 1e21 Pa*s forsterite reference (~3.5e20 Pa*s at 1600 K, asthenosphere ~3.5e19 Pa*s), while Archean deep
// melting dehydration bounds the hot-mantle viscosity floor near 6e19 Pa*s so convection stays Earth-like (~2-6 cm/yr)
// across both hot Archean (1880 K) and cool modern (1600-1680 K) epochs.
inline constexpr double upperMantleToBulkReferenceViscosityRatio = 0.35;
inline constexpr double minimumConvectingMantleViscosityPascalSeconds = 6.0e19;
inline constexpr double maximumConvectingMantleViscosityPascalSeconds = 1.0e24;

// Molecular mantle thermal diffusivity floor (kappa_m = 1.01e-6 m^2/s) plus Prandtl mixing-length convective eddy
// diffusivity factor alpha_eddy = 0.18 (kappa_eff = kappa_m + alpha_eddy * C_stokes * Delta T_conv; Tozer 1972;
// Turcotte & Schubert 2014). Paired with exact 0.5 incompressible vertical continuity w/D = 0.5*div(v_h), keeps
// bottom-up linear stability supercritical strictly for broad whole-mantle modes l = 2..4 (growth/damping ~ 1.5..2.2)
// while damping compact circular l >= 5 Benard plumes so top-down linear slabs and ridges organize mantle convection.
inline constexpr double molecularMantleThermalDiffusivitySquareMetersPerSecond = 1.01e-6;
inline constexpr double eddyThermalDiffusivityMixingFactor = 0.18;

// Broad upper-mantle convective thermal anomaly amplitude relative to CMB superadiabatic jump (Dalton, Langmuir & Gale
// 2014, Science: ~+-100-140 K broad upper-mantle potential temperature variation across 2,000-4,000 km cells; Farnetani
// 1997; Lay, Hernlund & Buffett 2008). Drops smoothly to 0 K as a small planetary core cools to the mantle adiabat.
inline constexpr double coreBoundaryPlumeExcessFraction = 0.11;

// Upper-channel Couette entrainment fraction of surface plate velocity in the 670 km asthenospheric/upper-mantle layer
// (Hager & O'Connell 1981; Turcotte & Schubert 2014 Ch. 6): moving plates shear and advect upper-mantle thermal
// anomalies laterally, injecting toroidal plate shear and breaking stationary circular Benard plume lock-in.
inline constexpr double upperChannelCouettePlateEntrainmentFraction = 0.35;

// Continental thermal blanketing & Wilson cycle supercontinent breakup (Gurnis 1988; Coltice et al. 2007, Geology 35,
// 391-394; Rolf, Coltice & Tackley 2012): insulating mature felsic continents (quadratic response H_f^2 / (H_f^2 +
// (22 km)^2), 60 Myr timescale -> ~260 Myr effective supercontinent warming) accumulate sub-continental mantle warming
// to trigger Pangea-like rifting and breakup while leaving oceanic crust and thin arcs free to cool and subduct.
inline constexpr double continentalBlanketingHalfThicknessMeters = 22'000.0;
inline constexpr double continentalThermalBlanketingTimescaleSeconds = 60.0e6 * chronology::secondsPerJulianYear;

// Screened Helmholtz solver parameters (well-conditioned SPD scalar solve; 200 iterations converges cleanly on L1..L7).
inline constexpr std::uint32_t maximumHelmholtzSolverIterations = 200U;
inline constexpr double helmholtzSolverRelativeTolerance = 1.0e-5;

// CFL safety factor for strictly monotone upwind horizontal mantle heat advection (lateral eddy diffusion is implicit).
inline constexpr double mantleAdvectionCflNumber = 0.40;
inline constexpr std::uint32_t maximumMantleAdvectionSubsteps = 128U;

// Arrhenian convecting upper-mantle viscosity from credited olivine EOS (Karato & Wu 1993; docs/credits.md).
[[nodiscard]] inline double computeUpperMantleViscosityPascalSeconds(double mantleTemperatureKelvin) noexcept {
    constexpr double gasConstant = material::universalGasConstantJoulesPerMoleKelvin;
    constexpr double activationEnergy = thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole;
    constexpr double referenceViscosity =
        thermodynamics::forsteriteEquationOfState.solidReferenceViscosityPascalSeconds;
    constexpr double referenceTemperature = thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin;

    const double clampedTemperature = std::max(mantleTemperatureKelvin, 600.0);
    const double exponent = std::clamp(
        (activationEnergy / gasConstant) * ((1.0 / clampedTemperature) - (1.0 / referenceTemperature)), -12.0, 12.0);
    return std::clamp(upperMantleToBulkReferenceViscosityRatio * referenceViscosity * std::exp(exponent),
                      minimumConvectingMantleViscosityPascalSeconds, maximumConvectingMantleViscosityPascalSeconds);
}

[[nodiscard]] inline double computeAsthenosphereViscosityPascalSeconds(double mantleTemperatureKelvin) noexcept {
    return asthenosphereViscosityRatio * computeUpperMantleViscosityPascalSeconds(mantleTemperatureKelvin);
}

} // namespace derivean::simulation::columnMantle
