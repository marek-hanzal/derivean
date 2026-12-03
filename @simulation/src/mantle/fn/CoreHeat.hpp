#pragma once

namespace derivean::mantle {

// PREM / Barnes et al. (2020) Table 10 core physical constants (credits/planet.md).
inline constexpr double CoreRadiusM = 3.480e6;
inline constexpr double CoreMassKg = 1.95e24;

struct CoreHeatExchange {
    double boundaryKelvin{};
    double toMantleJm2{};
};

double innerCoreRadiusM(double boundaryKelvin);
double coreEnthalpyJm2(double boundaryKelvin);
double cmbHeatFluxSurfaceWm2(double boundaryKelvin, double mantlePotentialKelvin);
CoreHeatExchange exchangeCoreHeat(double boundaryKelvin, double mantlePotentialKelvin, double seconds);

} // namespace derivean::mantle
