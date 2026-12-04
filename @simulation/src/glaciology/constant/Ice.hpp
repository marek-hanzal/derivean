#pragma once

#include "astronomy/constant/Sky.hpp"
#include "physics/constant/Codata.hpp"
#include "physics/constant/Earth.hpp"
#include "physics/constant/Water.hpp"
#include "radiation/fn/WaterPhase.hpp"

namespace derivean::glaciology {

// Core glacier-ice physical & rheological constants (Paterson 1994; Cuffey & Paterson 2010;
// Glen 1955; Hock 2003; Peltier 1974; Lambeck 1993; Turcotte & Schubert 2014, docs/credits/ice.md).
inline constexpr double IceDensityKgM3 = 917.0;                // kg/m^3, glacier ice density (Cuffey & Paterson 2010 Table 2.1)
inline constexpr double IceToWaterRatio = IceDensityKgM3 / physics::LiquidEquivalentDensity;
inline constexpr double IceMeltingPointK = 273.15;             // K, standard atmospheric melting point of water ice
inline constexpr double IceTriplePointMinK = 251.165;          // K, Ice Ih-III-Liquid triple point (Wagner et al. 2011)
inline constexpr double IceLatentHeatJkg = radiation::IceFusionJkg; // J/kg, latent heat of fusion (333.55 kJ/kg)
inline constexpr double IceConductivityWmK = 2.1;              // W/(m K), glacier ice thermal conductivity (Paterson 1994 Table 10.1)
inline constexpr double IceThermalDiffusivityM2S = 1.09e-6;    // m^2/s, glacier ice thermal diffusivity (Paterson 1994 Table 10.1)
inline constexpr double IceThermalDiffusivityM2Yr = IceThermalDiffusivityM2S * astronomy::JulianYear;

// Clausius-Clapeyron pressure-melting slope beta_CC (Paterson 1994 Ch. 10; Cuffey & Paterson 2010 §9.2.1).
inline constexpr double ClausiusClapeyronPureKPerPa = 7.42e-8;   // K/Pa, pure air-free ice
inline constexpr double ClausiusClapeyronAirSatKPerPa = 9.8e-8;  // K/Pa, air-saturated glacier ice

// Glen (1955) / Cuffey & Paterson (2010 Table 3.4) polycrystalline ice creep law (n = 3).
inline constexpr double GlenExponentN = 3.0;
inline constexpr double GlenTransitionKelvin = 263.15;           // K (-10 C Arrhenius regime knee)
inline constexpr double GlenRateAtTransitionPa3S = 3.5e-25;      // Pa^-3 s^-1, A(-10 C) recommended value
inline constexpr double ColdIceActivationJMol = 60'000.0;        // J/mol, Q_c below -10 C
inline constexpr double WarmIceActivationJMol = 115'000.0;       // J/mol, Q_c above -10 C

// Basal sliding & plastic yield ceiling (Weertman 1957; Paterson 1994; Cuffey & Paterson 2010 §8.10.2).
inline constexpr double IceBasalYieldStressPa = 100.0e3;         // Pa, plastic basal yield stress tau_0
inline constexpr double WeertmanSlidingCoeff = 1.0e-8;           // m/(yr Pa^2), u_s = 100 m/yr at tau_b = 100 kPa
inline constexpr double GroundedIceOccupancyThresholdM = 10.0;   // m, grounded ice sheet threshold for occupancy memory

// Positive-degree-day surface melt factors (Hock 2003 Table 2; Paterson 1994 Ch. 4).
inline constexpr double DegreeDaySnowMeltMPerDayK = 0.004;       // m w.e./(day K), snow PDD factor (3-5 mm/(d K))
inline constexpr double DegreeDayIceMeltMPerDayK = 0.008;        // m w.e./(day K), bare glacier ice PDD factor (6-10 mm/(d K))
inline constexpr double ModernGlobalPrecipMPerYr = 1.0;          // m/yr, Earth reference precipitation at 288 K (Trenberth et al. 2007)

// Glacial Isostatic Adjustment (GIA) mantle viscoelastic relaxation reference parameters
// (Haskell 1935; Peltier 1974; Lambeck 1993; Turcotte & Schubert 2014 §6.10).
inline constexpr double HaskellGiaRefViscosityPaS = 1.0e21;      // Pa s, upper-mantle effective GIA reference viscosity
inline constexpr double GiaRefWavelengthM = 2.5e6;               // m, continental ice-sheet characteristic wavelength (Fennoscandia/Laurentide)

} // namespace derivean::glaciology
