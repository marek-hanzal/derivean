#pragma once

#include "material/catalog/type/SilicateMeltVogelFulcherParameters.hpp"

namespace derivean::simulation::material {

// Reproducible Giordano, Russell & Dingwell (2008, EPSL 271, Table 1) VFT melt viscosity model:
//   log10(eta [Pa*s]) = A + B / (T [K] - C), universal high-T limit A = -4.55 (+/- 0.21).
// All B and C pairs below are evaluated directly from Table 1 (mol% oxides, anhydrous 0 wt% H2O,
// 0 wt% F2O-1; molecular weights SiO2=60.0843, TiO2=79.8658, Al2O3=101.9613, FeO=71.8444,
// MnO=70.9374, MgO=40.3044, CaO=56.0774, Na2O=61.9789, K2O=94.1960, P2O5=141.9445 g/mol).
// Valid liquid-melt temperature range: T > C + 120 K through ~2600 K (0.1 MPa).
// Anhydrous Pyrolite / Peridotite (McDonough & Sun 1995, Table 3, wt%:
// SiO2 45.00, TiO2 0.20, Al2O3 4.45, FeO 8.05, MnO 0.135, MgO 37.80, CaO 3.55, Na2O 0.36, K2O 0.029, P2O5 0.021).
// Note: MgO=37.8 wt% exceeds GRD08 natural-volcanic calibration (~25-30 wt% MgO); high-MgO extrapolation
// yields eta(2000 K) = 0.068 Pa*s and eta(2400 K) = 0.012 Pa*s, consistent with Solomatov (2000).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherPeridotiteDry{-4.55, 4614.2, 636.4};

// Anhydrous Al-undepleted Munro Komatiite (Arndt 2008, wt%:
// SiO2 46.50, TiO2 0.35, Al2O3 7.50, FeO 11.20, MnO 0.18, MgO 26.50, CaO 7.20, Na2O 0.45, K2O 0.05, P2O5 0.03).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherKomatiiteDry{-4.55, 4531.4, 635.7};

// Anhydrous All-MORB Mean Basalt (Gale et al. 2013, Table 2, wt%:
// SiO2 50.47, TiO2 1.68, Al2O3 14.70, FeO 10.43, MnO 0.18, MgO 7.58, CaO 11.39, Na2O 2.79, K2O 0.16, P2O5 0.18).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherBasaltDry{-4.55, 5422.8, 614.8};

// Anhydrous Average Basaltic Andesite (Le Maitre 1976, wt%:
// SiO2 54.50, TiO2 1.05, Al2O3 16.50, FeO 8.40, MnO 0.15, MgO 5.20, CaO 8.40, Na2O 3.30, K2O 1.20, P2O5 0.20).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherBasalticAndesiteDry{-4.55, 6401.2, 564.3};

// Anhydrous Average Andesite (Le Maitre 1976, Table 4, wt%:
// SiO2 58.86, TiO2 0.88, Al2O3 17.22, FeO 6.80, MnO 0.15, MgO 3.53, CaO 6.92, Na2O 3.54, K2O 1.82, P2O5 0.28).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherAndesiteDry{-4.55, 7358.1, 522.2};

// Anhydrous Average Dacite (Le Maitre 1976, wt%:
// SiO2 65.80, TiO2 0.58, Al2O3 15.90, FeO 4.50, MnO 0.11, MgO 1.80, CaO 4.60, Na2O 4.10, K2O 2.40, P2O5 0.17).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherDaciteDry{-4.55, 9003.6, 441.2};

// Anhydrous Average Granite (Le Maitre 1976, Table 4, wt%:
// SiO2 72.04, TiO2 0.30, Al2O3 14.42, FeO 2.76, MnO 0.05, MgO 0.71, CaO 1.82, Na2O 3.69, K2O 4.12, P2O5 0.12).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherGraniteDry{-4.55, 10608.5, 362.4};

// Anhydrous Average Rhyolite (Le Maitre 1976, Table 4, wt%:
// SiO2 73.60, TiO2 0.28, Al2O3 13.45, FeO 2.02, MnO 0.06, MgO 0.38, CaO 1.15, Na2O 3.58, K2O 4.50, P2O5 0.07).
inline constexpr SilicateMeltVogelFulcherParameters vogelFulcherRhyoliteDry{-4.55, 11169.2, 335.6};

} // namespace derivean::simulation::material
