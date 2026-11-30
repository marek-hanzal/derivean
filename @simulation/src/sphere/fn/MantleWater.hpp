#pragma once

namespace derivean::sim {

struct SpherePlanet;

struct MantleWaterPartition {
    double meltKgM2;
    double isolatedKgM2;
    double trappedKgM2;
};

// Geologic water reservoirs in m³ of liquid equivalent.
double mantleWaterVolume(const SpherePlanet& planet);
double magmaticWaterVolume(const SpherePlanet& planet);
double rockWaterVolume(const SpherePlanet& planet);
double vaporWaterVolume(const SpherePlanet& planet);
// Relative geologic inventory error using the actual water in the spatial stocks.
double waterBudgetError(const SpherePlanet& planet);

double dissolvedWaterCapacity(double meltKgM2);
MantleWaterPartition mantleWaterAt(const SpherePlanet& planet, double potentialKelvin);

} // namespace derivean::sim
