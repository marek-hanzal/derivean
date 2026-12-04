#pragma once

namespace derivean::core { class Workers; }

namespace derivean::planet {

struct Planet;

struct SurfacePhaseBoundary {
    double liquidM3, vaporPa, kelvin, thermalResponse;
};

SurfacePhaseBoundary surfacePhaseBoundary(const Planet& planet);

// Distribute the bulk thermal solve's liquid change. Local stocks are in m^3
// liquid equivalent. Settling publishes their derived heads after the exchange.
void exchangeSurfacePhase(Planet& planet, SurfacePhaseBoundary before, core::Workers* workers);

} // namespace derivean::planet
