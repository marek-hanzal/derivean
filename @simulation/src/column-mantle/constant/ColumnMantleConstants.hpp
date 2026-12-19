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

// Physical viscosity bounds for dry olivine diffusion creep (Karato & Wu 1993, E* = 300 kJ/mol, eta_ref = 1e21 Pa*s at
// 1600 K, directly from credited forsteriteEquationOfState).
inline constexpr double minimumConvectingMantleViscosityPascalSeconds = 1.0e18;
inline constexpr double maximumConvectingMantleViscosityPascalSeconds = 1.0e24;

// Molecular mantle thermal diffusivity floor (kappa_m = 1.01e-6 m^2/s) plus Prandtl mixing-length convective eddy
// diffusivity factor alpha_eddy = 0.18 (kappa_eff = kappa_m + alpha_eddy * C_stokes * Delta T_plume; Tozer 1972;
// Turcotte & Schubert 2014). Keeps the effective Rayleigh cutoff self-regulated around Ra_eff ~ 1 / 0.18 = 5.5 across
// the entire Archean-to-present cooling trajectory so convection neither explodes into l >= 10 stripes nor dies into
// a frozen l = 2 mode as the mantle cools, while still shutting off cleanly when Delta T_plume -> 0 on a cold core.
inline constexpr double molecularMantleThermalDiffusivitySquareMetersPerSecond = 1.01e-6;
inline constexpr double eddyThermalDiffusivityMixingFactor = 0.18;

// Superadiabatic CMB plume excess temperature fraction reaching the upper mantle after adiabatic decompression and
// lower-mantle entrainment (Farnetani 1997; Lay, Hernlund & Buffett 2008: ~200-300 K plume excess on Earth for
// ~1100-1400 K CMB superadiabatic jump; drops smoothly to 0 K as a small planetary core cools to the mantle adiabat).
inline constexpr double coreBoundaryPlumeExcessFraction = 0.20;

// Continental thermal blanketing & Wilson cycle supercontinent breakup (Gurnis 1988; Coltice et al. 2007; Lenardic et
// al. 2011): insulating mature felsic continents (quadratic response H_f^2 / (H_f^2 + (20 km)^2)) suppress
// sub-continental cold oceanic slab downwelling and accumulate radiogenic/mantle heat beneath supercontinents over
// ~150 Myr while leaving thin oceanic/shelf fringes (< 5 km -> < 6% blanketing) free to cool and sink.
inline constexpr double continentalBlanketingHalfThicknessMeters = 20'000.0;
inline constexpr double continentalThermalBlanketingTimescaleSeconds = 150.0e6 * chronology::secondsPerJulianYear;

// Screened Helmholtz solver parameters (well-conditioned SPD scalar solve; 120 iterations converges cleanly on L1..L7).
inline constexpr std::uint32_t maximumHelmholtzSolverIterations = 120U;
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
    return std::clamp(referenceViscosity * std::exp(exponent), minimumConvectingMantleViscosityPascalSeconds,
                      maximumConvectingMantleViscosityPascalSeconds);
}

[[nodiscard]] inline double computeAsthenosphereViscosityPascalSeconds(double mantleTemperatureKelvin) noexcept {
    return asthenosphereViscosityRatio * computeUpperMantleViscosityPascalSeconds(mantleTemperatureKelvin);
}

} // namespace derivean::simulation::columnMantle
