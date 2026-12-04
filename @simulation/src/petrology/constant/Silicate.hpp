#pragma once

namespace derivean::petrology {

inline constexpr double MantleDensity = 3300.0; // kg/m³, shallow lithospheric mantle reference density

// Bulk silicate melting and thermal transport constants (Lebrun et al. 2013; Nikolaou et al. 2019;
// Parsons & Sclater 1977; Stein & Stein 1992, credits/planet.md).
inline constexpr double PrimordialSolidusK = 1500.0;
inline constexpr double PrimordialLiquidusK = 2000.0;
inline constexpr double SilicateFusionJkg = 4.0e5;                    // Lebrun et al. (2013), Table 1
inline constexpr double SilicateHeatCapacity = 1000.0;                // J/(kg K), Lebrun et al. (2013)
inline constexpr double SilicateConductivity = 3.138;                 // W/(m K), oceanic lithosphere thermal conductivity
inline constexpr double SilicateExpansion = 1.5e-5;                   // 1/K, effective depth average
inline constexpr double SilicateSolidusDepthSlope = 4450.0 / 3.0e6;   // K/m, Nikolaou et al. (2019), Eq. A6
inline constexpr double SilicateDensity = 4000.0;                     // kg/m³, effective bulk whole-mantle density

} // namespace derivean::petrology
