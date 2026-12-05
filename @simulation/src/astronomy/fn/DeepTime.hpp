#pragma once

#include "astronomy/type/DeepTime.hpp"

#include <cstdint>

namespace derivean::astronomy {

DeepTime deepTimeAt(double age);   // age: yr since the hot initial body

// Deterministic Milankovitch orbital forcing (eccentricity ~100/405 kyr, obliquity ~41 kyr,
// climatic precession ~19/23 kyr; Berger 1978; Laskar et al. 2004).
// `milankovitchAt` evaluates the instantaneous orbital state at `timeYears`.
// `milankovitchAveraged` analytically sinc-filters every harmonic mode over `windowYears`
// centered at `midTimeYears` so coarse multi-Myr geological steps remain smooth and alias-free.
MilankovitchState milankovitchAt(uint64_t seed, double timeYears);
MilankovitchState milankovitchAveraged(uint64_t seed, double midTimeYears, double windowYears);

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
