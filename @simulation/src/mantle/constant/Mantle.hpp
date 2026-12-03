#pragma once

namespace derivean::mantle {

inline constexpr double MantleDensity = 3300.0;              // kg/m³, shallow lithospheric mantle reference density
inline constexpr double ReferenceMantleKelvin = 1600.0;      // Present-Earth reference potential temperature
inline constexpr double MantleShellDepthM = 2.9e6;           // Monteux et al. (2016), credits/planet.md
inline constexpr double MantleUpperLayerDepthM = 660'000.0;  // Dziewonski & Anderson (1981), 660 km discontinuity
inline constexpr double MantleBlanketingDepthM = MantleUpperLayerDepthM;
inline constexpr double MantleAnomalyLayerM = 60'000.0;      // shallow sublid dynamic-topography support layer
inline constexpr double AsthenosphereBaseM = 410'000.0;      // 410 km olivine-wadsleyite transition (Dziewonski & Anderson 1981 PREM)
inline constexpr double UpperMantleDensity = 3380.0;         // kg/m³, PREM upper-mantle mean (shallow lid uses MantleDensity = 3300, whole-mantle bulk uses SilicateDensity = 4000)
inline constexpr double SilicateThermalDiffusivity = 1.0e-6; // m²/s, Turcotte & Schubert (2014)
inline constexpr double ReferenceMantleSpeedMPerYear = 0.04; // Zahirovic et al. (2015), credits/planet.md
// Rheological critical melt fraction separating solid-like mush from liquid suspension (Costa et al. 2009).
inline constexpr double CriticalMeltFraction = 0.35;
// Unified mantle reference viscosity profile (Paulson & Richards 2009; Mitrovica & Forte 2004;
// Jull & Kelemen 2001; Dziewonski & Anderson 1981, credits/planet.md).
inline constexpr double SubMohoRefViscosity = 1.0e20;        // Pa s, uppermost sub-continental mantle at 1123 K
inline constexpr double UpperMantleRefViscosity = 3.5e20;    // Pa s, 200-660 km upper-mantle mean
inline constexpr double BulkMantleRefViscosity = 1.5e21;     // Pa s, whole-mantle scaling reference
// Effective whole-mantle creep activation energy (Turcotte & Schubert 2014, §6.21; Korenaga 2013; Solomatov 1995).
inline constexpr double MantleActivationEnergyJmol = 240'000.0; // J/mol
// Minimum deep-mantle thermal plume excess above ambient ±40–80 K upper-mantle convection
// (Davies 1988; Sleep 1990; Herzberg et al. 2007; Dalton et al. 2014, credits/planet.md).
inline constexpr double MantlePlumeExcessK = 80.0;

// Bulk silicate melting and thermal transport constants (Lebrun et al. 2013; Nikolaou et al. 2019;
// Parsons & Sclater 1977; Stein & Stein 1992, credits/planet.md).
inline constexpr double PrimordialSolidusK = 1500.0;
inline constexpr double PrimordialLiquidusK = 2000.0;
inline constexpr double SilicateFusionJkg = 4.0e5;           // Lebrun et al. (2013), Table 1
inline constexpr double SilicateHeatCapacity = 1000.0;       // J/(kg K), Lebrun et al. (2013)
inline constexpr double SilicateConductivity = 3.138;        // W/(m K), oceanic lithosphere thermal conductivity
inline constexpr double SilicateExpansion = 1.5e-5;          // 1/K, effective depth average
inline constexpr double SilicateSolidusDepthSlope = 4450.0 / 3.0e6; // K/m, Nikolaou et al. (2019), Eq. A6
inline constexpr double SilicateDensity = 4000.0;            // kg/m³, effective bulk whole-mantle density

} // namespace derivean::mantle
