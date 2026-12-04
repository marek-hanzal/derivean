#pragma once

#include "astronomy/type/DeepTime.hpp"

namespace derivean::astronomy {

DeepTime deepTimeAt(double age);   // age: yr since the hot initial body

// s from noon to noon, for a sidereal day against the equinox.
double solarDay(double siderealDay);

// Single authoritative planetary spin summary at age `ageYears`:
// physical angular velocity `omegaRadPerSec` uses the sidereal day, while calendar `dayHours` uses solar day.
struct PlanetaryRotation {
    double siderealDaySec{};
    double solarDaySec{};
    double dayHours{};
    double omegaRadPerSec{};
};

PlanetaryRotation planetaryRotationAt(double ageYears);

} // namespace derivean::astronomy
