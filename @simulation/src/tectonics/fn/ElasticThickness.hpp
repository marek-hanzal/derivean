#pragma once

#include "petrology/constant/Crust.hpp"
#include "physics/constant/Water.hpp"

#include <cstddef>
#include <span>

namespace derivean::grid { struct IcoGrid; }
namespace derivean::rheology { struct LidState; }

namespace derivean::tectonics {

struct CrustState;
struct TectonicsState;

// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum derived from
// Parsons & Sclater (1977) Eq. 11 mid-ocean ridge depth (-2500 m below sea level) and
// White et al. (1992) normal oceanic basalt thickness (7.1 km): a zero-age ridge column
// with 7.1 km basalt floats at exactly -2500 m beneath z_sea = 0 (credits/planet.md).
inline constexpr double MidOceanRidgeDepthM = -2500.0;
inline constexpr double NormalOceanicBasaltM = 7'100.0;
inline constexpr double ReferenceDatum =
    MidOceanRidgeDepthM * (1.0 - physics::SeawaterDensity / petrology::AsthenosphereDensity)
    - NormalOceanicBasaltM * (1.0 - petrology::BasaltDensity / petrology::AsthenosphereDensity);
inline constexpr double QuartzElasticK = 600.0;        // wet-quartz brittle-ductile isotherm (Burov & Diament 1995)
inline constexpr double CratonQuartzElasticK = 723.0;  // dry granulite lower-crust decoupling isotherm (~450 C; Burov & Diament 1995)
inline constexpr double OlivineElasticK = 800.0;       // oceanic/mobile-belt olivine elastic core (Burov & Diament 1995; Watts 2001)
inline constexpr double CratonOlivineElasticK = 923.0; // dry depleted cratonic olivine elastic core (~650 C; Burov & Diament 1995)
inline constexpr double FlexRigidityPerTe3 =
    petrology::LithosphereYoungsModulusPa
    / (12.0 * (1.0 - petrology::LithospherePoissonRatio * petrology::LithospherePoissonRatio));

struct ElasticThicknessInput {
    const grid::IcoGrid& grid;
    const CrustState& crust;
    const rheology::LidState& lid;
    const TectonicsState& tectonics;
    std::span<const float> mantleTemp;
    double surfaceKelvin{};
    double surfaceThermalResponse{};
    double mantlePotentialKelvin{};
    double lithosphereM{};
    double ageYears{};
};

// Lachenbruch & Morgan (1990) Eq. 12 dry asthenospheric freeboard datum (m).
double referenceDatumM();

// Effective elastic thickness Te (Burov & Diament 1995; Watts 2001) and flexural rigidity D(Te).
double effectiveElasticThicknessAt(const ElasticThicknessInput& input, std::size_t cell, bool includeDamage, double radScale);
double effectiveElasticThicknessM(const ElasticThicknessInput& input, std::size_t cell, bool includeDamage = true);
double lithosphericFlexuralRigidity(double elasticThicknessM);

// Upper-crustal brittle fraction above the 600 K wet-quartz décollement isotherm (Beaumont 1981; Burov & Diament 1995).
double brittleCrustShareAt(const ElasticThicknessInput& input, std::size_t cell, double felsicM, double radScale);

} // namespace derivean::tectonics
