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
// v(u) = (rho_m * g * alpha_V * D^3 / eta) * (u^3/6 - 5u^2/16 + u/8) * grad(Phi), whose upper-layer mean is 1/102.
inline constexpr double stokesChannelFlowGeometricFactor = 102.0;

// Whole-mantle Helmholtz buoyancy smoothing length ratio l_conv / D_mantle = 0.65 (~1,880 km on Earth; Hager &
// O'Connell 1981; Dziewonski et al. 2010): selects Earth-like whole-mantle degree l = 2..5 superplumes and
// downwellings while strongly suppressing short-wavelength Swift-Hohenberg roll/stripe instabilities.
inline constexpr double wholeMantleSmoothingDepthRatio = 0.65;

// Low-viscosity asthenospheric channel thickness and viscosity ratio relative to bulk convecting upper mantle
// (Hager & O'Connell 1981; Richards et al. 2001: ~200 km asthenosphere ~0.1x bulk upper-mantle viscosity).
inline constexpr double asthenosphereChannelThicknessMeters = 200'000.0;
inline constexpr double asthenosphereViscosityRatio = 0.10;

// Physical viscosity bounds for dry olivine diffusion creep (Karato & Wu 1993, E* = 300 kJ/mol, eta_ref = 1e21 Pa*s at
// 1600 K, directly from credited forsteriteEquationOfState).
inline constexpr double minimumConvectingMantleViscosityPascalSeconds = 1.0e18;
inline constexpr double maximumConvectingMantleViscosityPascalSeconds = 1.0e24;

// Effective lateral eddy/convective thermal diffusivity in the convecting upper mantle (Turcotte & Schubert 2014):
// convective eddy mixing scale ~ 4.5e-4 m^2/s, setting the linear Rayleigh-Benard supercritical cutoff right between
// whole-mantle spherical harmonic degrees l = 2..5 (Earth-scale superplumes & downwellings) and l >= 7 (short rolls).
inline constexpr double lateralMantleThermalDiffusivitySquareMetersPerSecond = 4.5e-4;

// Superadiabatic CMB plume excess temperature fraction reaching the upper mantle after adiabatic decompression and
// lower-mantle entrainment (Farnetani 1997; Lay, Hernlund & Buffett 2008: ~200-300 K plume excess on Earth for
// ~1100-1400 K CMB superadiabatic jump; drops smoothly to 0 K as a small planetary core cools to the mantle adiabat).
inline constexpr double coreBoundaryPlumeExcessFraction = 0.20;

// Screened Helmholtz solver parameters (well-conditioned SPD scalar solve; converges to <1e-5 in ~15-25 iterations).
inline constexpr std::uint32_t maximumHelmholtzSolverIterations = 60U;
inline constexpr double helmholtzSolverRelativeTolerance = 1.0e-5;

// CFL safety factor for strictly positivity-preserving conservative upwind advection of mantle internal energy.
inline constexpr double mantleAdvectionCflNumber = 0.40;
inline constexpr std::uint32_t maximumMantleAdvectionSubsteps = 32U;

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
