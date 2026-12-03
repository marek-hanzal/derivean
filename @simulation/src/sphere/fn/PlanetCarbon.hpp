#pragma once

#include "hydrology/type/RiverExchange.hpp"

#include <span>

namespace derivean::planet {
struct Planet;
} // namespace derivean::planet

namespace derivean::core { class Workers; }

namespace derivean::sim {
struct MagmaCarbonPartition {
    double mobileKgM2{};      // carbon as CO₂ equivalent in gas and exchanging melt
    double solubilityPerPa{};  // kg/m² CO₂ equivalent in melt and newly formed crystals per Pa
    double liquidShare{};     // fraction of solubilized carbon still connected after crystallization
};

void seedPlanetCarbon(planet::Planet& planet);
MagmaCarbonPartition magmaCarbonAt(const planet::Planet& planet, double meltKgM2);
void commitMagmaCarbon(planet::Planet& planet, double gasKgM2, double dissolvedKgM2);
double atmosphericCarbonMol(const planet::Planet& planet);
double carbonBudgetError(const planet::Planet& planet);
double calciumBudgetError(const planet::Planet& planet);

void emitMantleCarbon(planet::Planet& planet, double emittedMol);
void stepSlabCarbon(planet::Planet& planet, double sinkingFraction, double drainedFraction,
                    double arcDissolvedMol = 0.0, bool useFallbackReturn = true);
void stepPlanetCarbon(planet::Planet& planet, double dtYears, core::Workers* workers,
                      std::span<const hydrology::RiverExchange> stepExchange = {});

} // namespace derivean::sim
