#pragma once

#include "sphere/type/SphereRiverExchange.hpp"

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;

struct MagmaCarbonPartition {
    double mobileKgM2{};      // carbon as CO₂ equivalent in gas and exchanging melt
    double solubilityPerPa{};  // kg/m² CO₂ equivalent in melt and newly formed crystals per Pa
    double liquidShare{};     // fraction of solubilized carbon still connected after crystallization
};

void seedPlanetCarbon(SpherePlanet& planet);
MagmaCarbonPartition magmaCarbonAt(const SpherePlanet& planet, double meltKgM2);
void commitMagmaCarbon(SpherePlanet& planet, double gasKgM2, double dissolvedKgM2);
double atmosphericCarbonMol(const SpherePlanet& planet);
double carbonBudgetError(const SpherePlanet& planet);
double calciumBudgetError(const SpherePlanet& planet);

double batchMeltCarbonFraction(double melt);
double basaltCarbonCapacityMolPerKg(double pressurePa);
void emitMantleCarbon(SpherePlanet& planet, double emittedMol);
void stepSlabCarbon(SpherePlanet& planet, double sinkingFraction, double drainedFraction,
                    double arcDissolvedMol = 0.0, bool useFallbackReturn = true);
void stepPlanetCarbon(SpherePlanet& planet, double dtYears, core::Workers* workers,
                      std::span<const SphereRiverExchange> stepExchange = {});

} // namespace derivean::sim
