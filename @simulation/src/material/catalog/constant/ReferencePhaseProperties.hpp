#pragma once

namespace derivean::simulation::material {

// Pure H2O Ice Ih <-> Liquid Water specific enthalpy of fusion [J/kg]:
// Feistel (2003, Prog. Oceanogr. 58, p. 83 / PDF p. 41) reports ~333.5 kJ/kg near the triple point
// (273.16 K, 611.657 Pa). Feistel & Wagner (2006, IAPWS-06 / TEOS-10) refine this to 333,445 J/kg at
// the triple point and 333,426.5 J/kg at normal pressure (273.15 K, 101.325 kPa), within 0.022%.
inline constexpr double pureWaterIceLatentHeatFusionJoulesPerKilogram = 333500.0;

// Silicate fusion enthalpy reference families [J/kg] at 101.325 kPa:
// - Mafic/ultramafic silicates: 400 kJ/kg (Solomatov 2000; Lebrun et al. 2013; Turcotte & Schubert 2014).
// - Intermediate/felsic crustal silicates: 350 kJ/kg (Kojitani & Akaogi 1997; Turcotte & Schubert 2014).
inline constexpr double maficSilicateLatentHeatFusionJoulesPerKilogram = 4.0e5;
inline constexpr double felsicSilicateLatentHeatFusionJoulesPerKilogram = 3.5e5;

// Molten silicate surface tension [N/m] at 1473-1673 K (Walker & Mullins 1981).
inline constexpr double silicateMeltSurfaceTensionNewtonsPerMeter = 0.36;

} // namespace derivean::simulation::material
