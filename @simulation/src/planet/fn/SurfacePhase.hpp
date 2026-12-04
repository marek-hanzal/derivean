#pragma once

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::planet {

struct Planet;

// Withdraw proportionally to positive weights, capped by each stock.
// Both spans have the same size. Returns the actual withdrawal in m^3.
double withdrawLiquid(std::span<double> stock, std::span<const double> weights, double requestedM3);

struct SurfacePhaseBoundary {
    double liquidM3, vaporPa, kelvin, thermalResponse;
};

SurfacePhaseBoundary surfacePhaseBoundary(const Planet& planet);

// Distribute the bulk thermal solve's liquid change. Local stocks are in m^3
// liquid equivalent. Settling publishes their derived heads after the exchange.
void exchangeSurfacePhase(Planet& planet, SurfacePhaseBoundary before, core::Workers* workers);

} // namespace derivean::planet
