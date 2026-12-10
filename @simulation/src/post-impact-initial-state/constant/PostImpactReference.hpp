#pragma once

#include "gravity/constant/NewtonianGravitationalConstant.hpp"

#include <numbers>

namespace derivean::simulation::postImpact {

// Earth-scale geometry from GRS 80 and the Wang, Lineweaver & Ireland (2018) reference inventory.
inline constexpr double surfaceRadiusMeters = 6'371'000.0;
inline constexpr double coreRadiusMeters = 3'480'000.0;
inline constexpr double totalMassKilograms = 5.9722e24;
inline constexpr double surfaceGravityMetersPerSecondSquared =
    gravity::newtonianGravitationalConstantCubicMetersPerKilogramSecondSquared * totalMassKilograms /
    (surfaceRadiusMeters * surfaceRadiusMeters);
inline constexpr double coreMassFraction = 0.325;
inline constexpr double coreMassKilograms = totalMassKilograms * coreMassFraction;
inline constexpr double mantleMassKilograms = totalMassKilograms - coreMassKilograms;
inline constexpr double coreVolumeCubicMeters =
    (4.0 * std::numbers::pi / 3.0) * coreRadiusMeters * coreRadiusMeters * coreRadiusMeters;
inline constexpr double mantleVolumeCubicMeters =
    (4.0 * std::numbers::pi / 3.0) * (surfaceRadiusMeters - coreRadiusMeters) *
    (surfaceRadiusMeters * surfaceRadiusMeters + surfaceRadiusMeters * coreRadiusMeters +
     coreRadiusMeters * coreRadiusMeters);
inline constexpr double coreDensityKilogramsPerCubicMeter = coreMassKilograms / coreVolumeCubicMeters;
inline constexpr double mantleDensityKilogramsPerCubicMeter = mantleMassKilograms / mantleVolumeCubicMeters;

// Lebrun et al. (2013), section 2.1, Table 1 and equation B13 with m = 0.
inline constexpr double mantlePotentialTemperatureKelvin = 4'000.0;
inline constexpr double mantleSpecificHeatJoulesPerKilogramKelvin = 1'000.0;
inline constexpr double mantleSurfaceExpansionPerKelvin = 3.0e-5;
inline constexpr double mantleReferenceBulkModulusPascals = 200.0e9;
inline constexpr double mantleBulkModulusPressureDerivative = 4.0;

// Davies (2015), Table 2, and Li et al. (2022), section 5.
inline constexpr double coreThermalExpansionPerKelvin = 1.35e-5;
inline constexpr double coreSpecificHeatJoulesPerKilogramKelvin = 850.0;

} // namespace derivean::simulation::postImpact
