#pragma once

#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"
#include "planet/type/Planet.hpp"

#include <cstddef>

namespace derivean::isostasy {

// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum derived from
// Parsons & Sclater (1977) Eq. 11 mid-ocean ridge depth (-2500 m below sea level) and
// White et al. (1992) normal oceanic basalt thickness (7.1 km): a zero-age ridge column
// with 7.1 km basalt floats at exactly -2500 m beneath z_sea = 0 (credits/planet.md).
inline constexpr double MidOceanRidgeDepthM = -2500.0;
inline constexpr double NormalOceanicBasaltM = 7'100.0;
inline constexpr double ReferenceDatum =
    MidOceanRidgeDepthM * (1.0 - physics::SeawaterDensity / petrology::AsthenosphereDensity)
    - NormalOceanicBasaltM * (1.0 - petrology::BasaltDensity / petrology::AsthenosphereDensity);
inline constexpr double QuartzElasticK = 600.0;  // wet-quartz brittle-ductile isotherm (Burov & Diament 1995)
inline constexpr double OlivineElasticK = 800.0; // olivine elastic core isotherm (Burov & Diament 1995; Watts 2001)
inline constexpr double FlexRigidityPerTe3 =
    petrology::LithosphereYoungsModulusPa
    / (12.0 * (1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio));

// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum (m).
double referenceDatumM();

// Effective elastic thickness Te (Burov & Diament 1995; Watts 2001) and flexural rigidity D(Te).
double effectiveElasticThicknessAt(const planet::Planet& planet, size_t cell, bool includeDamage, double radScale);
double effectiveElasticThicknessM(const planet::Planet& planet, size_t cell, bool includeDamage = true);
double lithosphericFlexuralRigidity(double elasticThicknessM);

// Upper-crustal brittle fraction above the 600 K wet-quartz décollement isotherm (Beaumont 1981; Burov & Diament 1995).
double brittleCrustShareAt(const planet::Planet& planet, size_t cell, double felsicM, double radScale);

} // namespace derivean::isostasy
