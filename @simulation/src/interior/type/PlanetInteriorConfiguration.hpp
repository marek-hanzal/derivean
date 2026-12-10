#pragma once

#include "material/constant/ThermodynamicConstants.hpp"

#include <cstdint>

namespace derivean::simulation::interior {

// Authoritative Bulk Silicate Earth (BSE) deep interior heat engine parameters
// (Turcotte & Schubert 2014 Ch. 4 & 6; Korenaga 2008; Dye 2012; Solomatov 2000).
struct PlanetInteriorConfiguration {
    bool enableInteriorGeothermalHeat = true;
    bool enableRadiogenicDecay = true;
    bool enableCrustalGrowth = true;

    // Effective mantle reservoir column parameters:
    // M_mantle = 4 * pi * R_earth^2 * rho_m * H_m ~= 4.01e24 kg (Turcotte & Schubert 2014).
    // C_mantle = rho_m * c_p,m * H_m ~= 9.827e12 J / (m^2 * K).
    double mantleReferenceDensityKilogramsPerCubicMeter = 4450.0;
    double mantleSpecificHeatCapacityJoulesPerKilogramKelvin = 1250.0;
    double mantleEffectiveThermalThicknessMeters = 1766700.0;
    double initialMantlePotentialTemperatureKelvin = 2250.0;
    double minimumMantleTemperatureKelvin = material::cosmicMicrowaveBackgroundTemperatureKelvin;

    // Present-day (t_ref = 4.568 Gyr) Bulk Silicate Earth 4-isotope radiogenic specific powers [W/kg]
    // and half-lives [s] (Turcotte & Schubert 2014 Table 4.2; Steiger & Jager 1977 K-40 half-life 1.251 Gyr;
    // Dye 2012 BSE ~20 TW total budget; Korenaga 2008):
    // Present-day total = 5.218e-12 W/kg (~20.9 TW at 4.568 Gyr, ~21.2 TW at 4.500 Gyr); Year-0 = ~104.6 TW.
    double radiogenicReferenceAgeSeconds = 4.568e9 * 365.25 * 86400.0;
    double uranium238PresentPowerWattsPerKilogram = 2.02e-12;
    double uranium238HalfLifeSeconds = 4.468e9 * 365.25 * 86400.0;
    double uranium235PresentPowerWattsPerKilogram = 0.088e-12;
    double uranium235HalfLifeSeconds = 0.7038e9 * 365.25 * 86400.0;
    double thorium232PresentPowerWattsPerKilogram = 2.21e-12;
    double thorium232HalfLifeSeconds = 14.05e9 * 365.25 * 86400.0;
    double potassium40PresentPowerWattsPerKilogram = 0.90e-12;
    double potassium40HalfLifeSeconds = 1.251e9 * 365.25 * 86400.0;

    // Series thermal resistance between mantle and surface:
    // G = k_crust / (d_crust + d_boundaryLayer) (Turcotte & Schubert 2014 Ch. 4).
    // Convective lithosphere equilibrium scales with mantle temperature via Nusselt parameterization
    // q_conv(T_m, T_s) = q_ref * ((T_m - T_s) / (T_ref - 300))^n (Korenaga 2008).
    double crustThermalConductivityWattsPerMeterKelvin = 3.0;
    double convectiveBoundaryLayerMinimumThicknessMeters = 250.0;
    double convectiveReferenceTemperatureKelvin = 1600.0;
    double convectiveReferenceHeatFluxWattsPerSquareMeter = 0.080;
    double convectiveNusseltExponent = 2.5;
    double crustThermalDiffusivitySquareMetersPerSecond = 1.0e-6;
    double maximumLithosphereThicknessMeters = 150000.0;
    // Silicate solidus threshold above which mobile surface melt can erode solidified silicate crust
    // (prevents cold liquid Water at ~280 K from melting silicate rock crust, #93).
    double crustSolidusTemperatureKelvin = 1400.0;

    // Negative sentinel auto-initializes 0 m crust for molten silicate magma oceans and convective
    // equilibrium lithosphere for pre-solidified or liquid-water surface regimes.
    double initialCrustThicknessMeters = -1.0;

    // Slice 4.2b (#106): Emergent 2-layer Rayleigh-Benard mantle convection & self-nucleating volcanic plumes
    // (Rayleigh 1916; Chandrasekhar 1961; Turing 1952; Schubert, Turcotte & Olson 2001; Sleep 1990; Moore & Webb 2013).
    // Splits total BSE mantle heat capacity C_tot = rho_m * c_p,m * H_m into upper asthenosphere (f_u * C_tot)
    // and deep convecting lower mantle ((1 - f_u) * C_tot) with exact mass-weighted initial mean T_m0 = 2250 K.
    bool enableMantleConvectionAndPlumes = true;
    // Exact binary dyadic fraction 5/32 = 0.15625 (H_u ~= 276 km asthenosphere, H_l ~= 1491 km lower mantle)
    // so f_u and (1 - f_u) = 27/32 are bit-exact in both FP64 and GPU FP32 (zero systematic 2-layer exchange drift).
    double upperMantleHeatCapacityFraction = 0.15625;
    double upperMantleInitialTemperatureOffsetKelvin = -400.0;
    double initialMantlePerturbationRmsKelvin = 7.0;
    double initialMantlePerturbationSmoothingLengthMeters = 450000.0;
    double broadInhibitionLengthMeters = 1000000.0;
    double upperMantleLateralDiffusivitySquareMetersPerSecond = 0.25;
    double lowerMantleLateralDiffusivitySquareMetersPerSecond = 160.0;
    double broadInhibitionDiffusivitySquareMetersPerSecond = 220.0;
    // Physical Rayleigh-Benard buoyancy instability parameters (Rayleigh 1916; Chandrasekhar 1961;
    // Malkus & Veronis 1958; Solomatov 2000; Turcotte & Schubert 2014):
    // Ra_loc = (rho_m * g * alpha * max(T_l - T_u, 0) * H_u^3) / (kappa_m * eta(T_u)) > Ra_c = 27*pi^4/4 ~= 657.51.
    // Dry olivine dislocation-creep Frank-Kamenetskii scale theta_FK = R*T^2/E_a ~= 52.7 K at 1850 K (E_a ~= 540 kJ/mol).
    // Real solid-state upper-mantle viscosity eta_ref ~= 1.95e22 Pa*s places the post-Theia asthenosphere marginally
    // supercritical (Ra_0 ~= 669 > Ra_c = 657.51), with Malkus-Veronis linear onset S(eps) = eps / (1 + eps^(2/3))
    // and Turing lateral return-flow inhibition gain (Turing 1952) capping active plume area to localized provinces.
    double mantleThermalExpansivityPerKelvin = 3.0e-5;
    double mantleThermalDiffusivitySquareMetersPerSecond = 1.0e-6;
    double mantleReferenceViscosityPascalSeconds = 1.95e22;
    double mantleViscosityTemperatureScaleKelvin = 52.7;
    double rayleighBenardCriticalRayleighNumber = 657.5113644795163;
    double rayleighBenardAnomalyScaleKelvin = 20.0;
    double rayleighBenardInhibitionGain = 4.5;
    double rayleighBenardPlumeConductanceWattsPerSquareMeterKelvin = 420.0;
    double rayleighBenardMaxPlumeConductanceWattsPerSquareMeterKelvin = 6000.0;
    double plumeHeatPipeThresholdTemperatureKelvin = 2040.0;
    double plumeHeatPipeReferenceConductanceWattsPerSquareMeterKelvin = 320.0;
    double plumeBoundaryLayerThinningSensitivity = 2.4;

    // Optional legacy seeded Gaussian plume fallback (disabled by default: plumes self-nucleate organically).
    bool enableSeededPlumeFallback = false;
    std::uint32_t initialMantlePlumeCount = 0U;
    double plumeExcessTemperatureKelvin = 420.0;
    double plumeAngularRadiusRadians = 0.10;

    // Slice 4.3 (#95): Explicit 3-layer separation (Chemical Crust / Mechanical Lithosphere / Asthenosphere),
    // emergent magmatic differentiation (Peridotite -> Basalt -> Granite), crust age, and Airy + thermal isostasy
    // (Airy 1855; Turcotte & Schubert 2014 Ch. 2 & 4; McKenzie & Bickle 1988; Sleep 1990; Taylor & McLennan 1985).
    bool enableDifferentiationAndIsostasy = true;
    double mantleReferenceAsthenosphereDensityKilogramsPerCubicMeter = 3300.0; // Peridotite (Schon 2015)
    double maficCrustReferenceDensityKilogramsPerCubicMeter = 2950.0;          // Basalt (Schon 2015)
    double felsicCrustReferenceDensityKilogramsPerCubicMeter = 2680.0;         // Granite (Schon 2015)
    double primaryCrustExtractionFraction = 0.35;
    double plumeVolcanicExtractionRateMetersPerSecondAt100K = 4.0e-7;          // ~12.6 m/yr per 100 K excess, capped by 35 km lid
    double maximumChemicalCrustThicknessMeters = 35000.0;
    double crustalReworkingThresholdThicknessMeters = 1500.0;
    double crustalReworkingTemperatureThresholdKelvin = 1880.0;
    // Hadean heat-pipe basal anatexis & restite-delamination timescale matched to volcanic plateau buildup
    // so thick hot mafic basalt plateaus (Katz et al. 2003; C_liquid ~= 0.10-0.25) rework into Granite (f >= 0.70) over ~1-2 kyr.
    double crustalReworkingTimescaleSeconds = 200.0 * 365.25 * 86400.0;
    double plumeDynamicSwellDepthMeters = 120000.0;
    double lithosphericIsothermTemperatureKelvin = 1473.15;                    // 1200 C mechanical lithosphere base
    double maximumIsostaticReliefMeters = 9000.0;
};

} // namespace derivean::simulation::interior
