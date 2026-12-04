#pragma once

#include "tectonics/type/SurfaceExchange.hpp"
#include "petrology/constant/Crust.hpp"

#include <span>
#include <vector>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::carbon {

inline constexpr double CalciumOxideMolarMass = 0.056077; // kg/mol
// CaO mass fractions from Gale et al. (2013) and Rudnick & Gao (2003), credits/planet.md.
inline constexpr double MaficCaMolM3 = 0.1139 * petrology::BasaltDensity / CalciumOxideMolarMass;
inline constexpr double FelsicCaMolM3 = 0.0359 * petrology::FelsicDensity / CalciumOxideMolarMass;
// Upper extrusive permeable basalt hydrothermal reaction zone (~600 m; Alt & Teagle 1999;
// Coogan & Gillis 2013; Krissansen-Totton et al. 2018, Table S1), carbonation efficiency
// (~80%; Foley 2015, Eq. 11), and normal oceanic basalt thickness (7.1 km; White et al. 1992).
inline constexpr double SeafloorReactionDepthM = 600.0;
inline constexpr double SeafloorAlterationEfficiency = 0.80;
inline constexpr double ReferenceOceanicCrustM = 7100.0;

struct LandCellWeathering {
    double areaSolid{};
    double supplyRate{};
    double kineticBase{};
};

// Precomputed step-invariant surface weathering geometry/kinetics hoisted outside
// carbon substep loops so multi-substep solves avoid redundant full-grid scans.
struct CarbonWeatheringCache {
    bool valid{false};
    double landShare{};
    double marineBaseTotal{};
    double marineReactiveCapacityMol{};    // exposed upper ~600 m submarine basalt reactive Ca capacity (mol)
    double marineRidgeSupplyMolYr{};       // fresh submarine basalt reactive Ca emplacement rate from ridges (mol/yr)
    double initialReactiveSeafloorCaMol{}; // accessible reactive seafloor Ca stock snapshot at prepare time (mol)
    std::vector<LandCellWeathering> landCells;
};

struct CarbonWeatheringStep {
    double landMol{};
    double marineMol{};
    double marineReplenishedMol{};
    double nextReactiveSeafloorCaMol{};
};

CarbonWeatheringCache prepareCarbonWeathering(const planet::Planet& planet, core::Workers* workers = nullptr,
                                              std::span<const tectonics::SurfaceExchange> stepExchange = {},
                                              double exchangeDtYears = 0.0);
CarbonWeatheringStep stepCarbonWeathering(const CarbonWeatheringCache& cache, double reactiveSeafloorCaMol,
                                          double carbonPa, double oceanPH,
                                          double dtYears, double tempDriftK = 0.0);
double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH,
                             double dtYears, double tempDriftK = 0.0);

// Potential moles of divalent cations released from the committed surface
// during this interval. The carbon cycle debits the finite mineral inventory.
double weatherableCationsMol(const planet::Planet& planet, double carbonPa, double oceanPH,
                             double dtYears, core::Workers* workers = nullptr);

} // namespace derivean::carbon
