#pragma once

#include "chronology/constant/JulianTime.hpp"
#include "material/constant/ThermodynamicConstants.hpp"
#include "planet-columns/constant/PlanetColumnConstants.hpp"
#include "rheology/fn/ShearViscosity.hpp"
#include "thermodynamics/constant/MaterialEquationsOfState.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::columnMantle {

// Intentional simplification (replaces full 3D spherical Stokes-Boussinesq mantle convection solver):
// 2D poloidal Stokes overturning channel flow (Hager & O'Connell 1981; Forte & Mitrovica 2001; Turcotte & Schubert
// 2014 Ch. 6 Eq. 6.302) over an upper-mantle + transition-zone overturning depth D_conv = min(1,000 km, 0.40 *
// mantleDepth), bridging upper-mantle olivine creep and transition-zone return flow without inflating D^3 by deep
// lower-mantle depth while scaling cleanly to smaller planets (~3-7 cm/yr modern, ~8-16 cm/yr Archean).
inline constexpr double referenceUpperMantleConvectionDepthMeters = 1'000'000.0;
inline constexpr double maximumMantleDepthFractionForUpperChannel = 0.40;

// Closed-cell zero-net-flux overturning Stokes channel geometric denominator (Turcotte & Schubert 2014 Ch. 6;
// Hager & O'Connell 1981): solving eta * v''(z) = -rho_m * g * alpha_V * (z - D/2) * grad(Phi) + B with no-slip lid
// v(0)=0, free-slip base v'(D)=0, and zero net horizontal mass flux integral_0^D v dz = 0 gives
// v(z) = -(rho_m * g * alpha_V * D^3 / eta) * grad(Phi) * (xi^3/6 - 5*xi^2/16 + xi/8), whose upper-half mean
// (2 * integral_0^{1/2} v dxi) has the exact analytical geometric denominator 96.0 (factor 1/96).
inline constexpr double stokesChannelFlowGeometricFactor = 96.0;

// Channel-scale Helmholtz buoyancy smoothing length ratio l_conv / D_mantle = 0.34 (~980 km on Earth, matching the
// convecting upper-mantle/transition-zone depth D_conv ~= 1,000 km; Hager & O'Connell 1981; Zhong et al. 2007;
// Dziewonski et al. 2010): paired with the linear-stability eddy diffusivity floor below (alpha_lin = 0.34 applied to
// the actual overturning excess), peaks around medium-scale plume/trench modes l = 5 while growing whole-mantle
// l = 2..8 structure and strictly damping l >= 10 Benard grid foam without locking into axisymmetric l = 2..3 donuts.
inline constexpr double wholeMantleSmoothingDepthRatio = 0.34;

// Low-viscosity asthenospheric channel thickness and viscosity ratio relative to bulk convecting upper mantle
// (Hager & O'Connell 1981; Forte & Mitrovica 2001; Richards et al. 2001: ~200 km asthenosphere at ~1.5e19-4e19 Pa*s,
// i.e. 0.25x upper-mantle viscosity, transmitting realistic ~0.2-0.5 MPa convective basal tractions to the
// lithosphere).
inline constexpr double asthenosphereChannelThicknessMeters = 200'000.0;
inline constexpr double asthenosphereViscosityRatio = 0.25;

// Physical viscosity bounds for upper-mantle (0-670 km) olivine creep (Hager & O'Connell 1981; Forte & Mitrovica 2001,
// Nature 410, 1049; Karato & Wu 1993; Korenaga 2006, 2008, Rev. Geophys. 46:RG2007; Hirth & Kohlstedt 1996): the
// convecting upper mantle is ~0.35x the bulk/lower-mantle 1e21 Pa*s forsterite reference (~3.5e20 Pa*s at 1600 K),
// preserving pure unclamped Arrhenius creep across modern-to-Proterozoic 1500-1755 K while high-degree Archean
// melt-depletion dehydration stiffening and lower-mantle return-flow resistance floor hot Archean upper-mantle
// viscosity at 4.8e19 Pa*s (eta_eff >= 9.3e19 Pa*s, keeping Archean mantle convection in ~8-16 cm/yr).
inline constexpr double upperMantleToBulkReferenceViscosityRatio = 0.35;
inline constexpr double minimumConvectingMantleViscosityPascalSeconds = 4.8e19;
inline constexpr double maximumConvectingMantleViscosityPascalSeconds = 1.0e24;

// Molecular mantle thermal diffusivity derived from credited forsterite EOS (k / (rho * c_p) ~= 1.01e-6 m^2/s) plus
// Prandtl mixing-length convective eddy diffusivity (Tozer 1972; Turcotte & Schubert 2014):
// max(alpha_eddy * v_rms * D_conv, alpha_lin * C_stokes * DeltaT_upwell). With l_conv = 0.34 * D_mantle and
// alpha_lin = 0.34, linear stability peaks around l = 5 across both core-heated and internally heated regimes while
// strictly damping l >= 10 foam.
inline constexpr double molecularMantleThermalDiffusivitySquareMetersPerSecond =
    thermodynamics::forsteriteEquationOfState.thermalConductivityWattsPerMeterKelvin /
    (thermodynamics::forsteriteEquationOfState.referenceDensityKilogramsPerCubicMeter *
     thermodynamics::forsteriteEquationOfState.specificHeatCapacityJoulesPerKilogramKelvin);
inline constexpr double eddyThermalDiffusivityMixingFactor = 0.14;
inline constexpr double wholeMantleLinearStabilityDiffusivityFactor = 0.34;

// Broad upper-mantle convective thermal anomaly amplitude relative to CMB superadiabatic jump (Dalton, Langmuir & Gale
// 2014, Science: ~+-100-150 K broad upper-mantle potential temperature variation across 2,000-4,000 km cells; Farnetani
// 1997; Lay, Hernlund & Buffett 2008). Drops smoothly to 0 K as a planetary core cools to the mantle adiabat, while
// internally heated radiogenic/secular convection retains a surface-to-mantle boundary-layer thermal scale
// (0.055 * max(0, T_m - T_s) ~= 70-90 K on Earth, 0 K when isothermal) for slab cooling, downwelling, and local
// continental margin blanketing plus symmetric 0.80x internally-heated return upwelling.
inline constexpr double coreBoundaryPlumeExcessFraction = 0.13;
inline constexpr double internalConvectionTemperatureScaleFraction = 0.055;
inline constexpr double internalConvectionUpwellingReturnFraction = 0.80;

// Upper-channel Couette entrainment fraction of surface plate velocity in the 670 km asthenospheric/upper-mantle layer
// (Hager & O'Connell 1981; Turcotte & Schubert 2014 Ch. 6): moving plates shear and advect upper-mantle thermal
// anomalies laterally, injecting toroidal plate shear and breaking stationary circular Benard plume lock-in.
inline constexpr double upperChannelCouettePlateEntrainmentFraction = 0.35;

// Local convective continental-margin thermal blanketing (Gurnis 1988, Nature 332:695; Coltice et al. 2007, Geology
// 35:391-394; Rolf, Coltice & Tackley 2012, EPSL 351-352:134): conductive 1D lid insulation is owned locally by
// @simulation/src/column-thermal via H_L + H_keel, while buoyant felsic lids (half-thickness 16 km) suppress vertical
// surface-overturning cooling through craton interiors and redistribute blocked convective heat locally across the
// peri-continental boundary-layer exchange length (2.4 * D_conv ~= 2,400 km, spanning supercontinent cores while
// decaying exponentially to ~2e-4 at the antipode with zero global Robin-Hood teleportation) so sub-continental mantle
// warms and reverses into dispersal upwelling on the physical ~120-200 Myr Wilson-cycle timescale.
inline constexpr double continentalBlanketingHalfThicknessMeters = 16'000.0;
inline constexpr double continentalBlanketingExchangeDepthMultiplier = 2.4;
inline constexpr double continentalThermalBlanketingTimescaleSeconds = 85.0e6 * chronology::secondsPerJulianYear;
inline constexpr double continentalThermalBlanketingExcessMultiplier = 1.65;

// Smooth insulating buoyant-lid blanketing factor in [0, 1) from felsic crust thickness (Gurnis 1988; Coltice et al.
// 2007; Rolf, Coltice & Tackley 2012): shared consistently by local margin thermal blanketing, convergent slab-cooling
// suppression, and 2-layer vertical overturning suppression beneath continental interiors.
[[nodiscard]] inline double computeContinentalLidBlanketingFactor(double felsicThicknessMeters) noexcept {
    if (!(felsicThicknessMeters > 0.0)) {
        return 0.0;
    }
    const double felsicRatio = felsicThicknessMeters / continentalBlanketingHalfThicknessMeters;
    const double felsicRatioSquared = felsicRatio * felsicRatio;
    return felsicRatioSquared / (1.0 + felsicRatioSquared);
}

// Screened Helmholtz solver parameters (well-conditioned SPD scalar solve; 200 iterations converges cleanly on L1..L7).
inline constexpr std::uint32_t maximumHelmholtzSolverIterations = 200U;
inline constexpr double helmholtzSolverRelativeTolerance = 1.0e-5;
inline constexpr double conservativeDiffusionRelativeTolerance = 1.0e-6;

// CFL safety factor for strictly monotone conservative upwind horizontal mantle energy advection (lateral eddy
// diffusion is implicit). Up to 512 substeps prevent CFL clipping on hot Archean coarse steps.
inline constexpr double mantleAdvectionCflNumber = 0.40;
inline constexpr double maximumMantleAdvectionSubstepFraction = 0.45;
inline constexpr std::uint32_t maximumMantleAdvectionSubsteps = 512U;

// Arrhenian convecting upper-mantle viscosity evaluated through shared Karato & Wu (1993) solid creep rheology
// (@simulation/src/rheology/fn/SolidCreepViscosity.cpp; docs/credits.md).
[[nodiscard]] inline double computeUpperMantleViscosityPascalSeconds(double mantleTemperatureKelvin) noexcept {
    constexpr double referenceUpperMantleViscosity =
        upperMantleToBulkReferenceViscosityRatio *
        thermodynamics::forsteriteEquationOfState.solidReferenceViscosityPascalSeconds;
    const double clampedTemperature = std::max(mantleTemperatureKelvin, 600.0);
    const double creepViscosity = rheology::computePressureTemperatureCreepViscosityPascalSeconds(
        referenceUpperMantleViscosity, thermodynamics::forsteriteEquationOfState.solidReferencePressurePascals,
        clampedTemperature, thermodynamics::forsteriteEquationOfState.solidActivationEnergyJoulesPerMole,
        thermodynamics::forsteriteEquationOfState.activationVolumeCubicMetersPerMole,
        thermodynamics::forsteriteEquationOfState.solidReferenceTemperatureKelvin,
        thermodynamics::forsteriteEquationOfState.solidReferencePressurePascals);
    return std::clamp(creepViscosity, minimumConvectingMantleViscosityPascalSeconds,
                      maximumConvectingMantleViscosityPascalSeconds);
}

// Boundary-layer Ra^(2/3) effective overturning viscosity (Turcotte & Schubert 2014 Ch. 6 Eqs. 6.369-6.370):
//   eta_eff = eta_ref^(1/3) * eta_upper^(2/3)
// Matches linear Stokes viscosity identically at the 1600 K reference state (3.5e20 Pa*s) while scaling velocity as
// Ra^(2/3) ~ eta^(-2/3) and basal thermal-boundary-layer traction coupling eta_asth / delta_BL (with delta_BL ~
// H_asth * (eta_upper / eta_ref)^(1/3)) consistently across hot Archean and modern mantle temperatures.
[[nodiscard]] inline double computeEffectiveChannelViscosityPascalSeconds(double mantleTemperatureKelvin) noexcept {
    constexpr double referenceUpperMantleViscosityPascalSeconds =
        upperMantleToBulkReferenceViscosityRatio *
        thermodynamics::forsteriteEquationOfState.solidReferenceViscosityPascalSeconds;
    const double upperMantleViscosityPascalSeconds = computeUpperMantleViscosityPascalSeconds(mantleTemperatureKelvin);
    return std::cbrt(referenceUpperMantleViscosityPascalSeconds) *
           std::pow(upperMantleViscosityPascalSeconds, 2.0 / 3.0);
}

[[nodiscard]] inline double computeAsthenosphereViscosityPascalSeconds(double mantleTemperatureKelvin) noexcept {
    return asthenosphereViscosityRatio * computeEffectiveChannelViscosityPascalSeconds(mantleTemperatureKelvin);
}

} // namespace derivean::simulation::columnMantle
