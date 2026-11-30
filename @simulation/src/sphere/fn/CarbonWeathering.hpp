#pragma once

#include "sphere/constant/Crust.hpp"

namespace derivean::sim {

class Workers;
struct SpherePlanet;

inline constexpr double CalciumOxideMolarMass = 0.056077; // kg/mol
// CaO mass fractions from Gale et al. (2013) and Rudnick & Gao (2003), credits/planet.md.
inline constexpr double MaficCaMolM3 = 0.1139 * BasaltDensity / CalciumOxideMolarMass;
inline constexpr double FelsicCaMolM3 = 0.0359 * FelsicDensity / CalciumOxideMolarMass;

// Potential moles of divalent cations released from the committed surface
// during this interval. The carbon cycle debits the finite mineral inventory.
double weatherableCationsMol(const SpherePlanet& planet, double carbonPa, double oceanPH,
                             double dtYears, Workers* workers = nullptr);

} // namespace derivean::sim
