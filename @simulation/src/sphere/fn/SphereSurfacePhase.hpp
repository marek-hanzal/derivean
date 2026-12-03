#pragma once

#include <span>

namespace derivean::core { class Workers; }

namespace derivean::sim {

struct SpherePlanet;
// Withdraw proportionally to positive weights, capped by each stock.
// Both spans have the same size. Returns the actual withdrawal in m³.
double withdrawSphereLiquid(std::span<double> stock, std::span<const double> weights, double requestedM3);

struct SurfacePhaseBoundary {
    double liquidM3, vaporPa, kelvin, thermalResponse;
};

SurfacePhaseBoundary sphereSurfacePhaseBoundary(const SpherePlanet& planet);

// Distribute the bulk thermal solve's liquid change. Local stocks are in m³
// liquid equivalent. Settling publishes their derived heads after the exchange.
void exchangeSphereSurfacePhase(SpherePlanet& planet, SurfacePhaseBoundary before, core::Workers* workers);

} // namespace derivean::sim
