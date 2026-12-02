#pragma once

namespace derivean::sim {

inline constexpr double ReferenceMantleKelvin = 1600.0;      // Present-Earth reference potential temperature
inline constexpr double MantleShellDepthM = 2.9e6;           // Monteux et al. (2016), credits/planet.md
inline constexpr double MantleUpperLayerDepthM = 660'000.0;  // Dziewonski & Anderson (1981), 660 km discontinuity
inline constexpr double MantleBlanketingDepthM = MantleUpperLayerDepthM;
inline constexpr double MantleAnomalyLayerM = 60'000.0;      // shallow sublid dynamic-topography support layer
inline constexpr double UpperMantleDensity = 3380.0;         // kg/m³, PREM upper-mantle mean (shallow lid uses MantleDensity = 3300, whole-mantle bulk uses SilicateDensity = 4000)
inline constexpr double SilicateThermalDiffusivity = 1.0e-6; // m²/s, Turcotte & Schubert (2014)
inline constexpr double ReferenceMantleSpeedMPerYear = 0.04; // Zahirovic et al. (2015), credits/planet.md

} // namespace derivean::sim
