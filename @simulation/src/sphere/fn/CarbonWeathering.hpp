#pragma once

#include "sphere/constant/Crust.hpp"
#include "sphere/type/SphereRiverExchange.hpp"

#include <span>
#include <vector>

namespace derivean::sim {

class Workers;
struct SpherePlanet;

inline constexpr double CalciumOxideMolarMass = 0.056077; // kg/mol
// CaO mass fractions from Gale et al. (2013) and Rudnick & Gao (2003), credits/planet.md.
inline constexpr double MaficCaMolM3 = 0.1139 * BasaltDensity / CalciumOxideMolarMass;
inline constexpr double FelsicCaMolM3 = 0.0359 * FelsicDensity / CalciumOxideMolarMass;

struct LandCellWeathering {
    double areaSolid{};
    double supplyRate{};
    double kineticBase{};
};

// Precomputed step-invariant surface weathering geometry/kinetics hoisted outside
// PlanetCarbon's substep loop so multi-substep solves avoid redundant full-grid scans.
struct CarbonWeatheringCache {
    bool valid{false};
    double landShare{};
    double marineBaseTotal{};
    double marineCap{};
    std::vector<LandCellWeathering> landCells;
};

CarbonWeatheringCache prepareCarbonWeathering(const SpherePlanet& planet, Workers* workers = nullptr,
                                              std::span<const SphereRiverExchange> stepExchange = {},
                                              double exchangeDtYears = 0.0);
double weatherableCationsMol(const CarbonWeatheringCache& cache, double carbonPa, double oceanPH,
                             double dtYears, double tempDriftK = 0.0);

// Potential moles of divalent cations released from the committed surface
// during this interval. The carbon cycle debits the finite mineral inventory.
double weatherableCationsMol(const SpherePlanet& planet, double carbonPa, double oceanPH,
                             double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
