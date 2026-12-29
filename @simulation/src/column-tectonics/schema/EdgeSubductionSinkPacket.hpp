#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Per-edge one-sided convergent subduction sink packet evaluated in Edge Pass 2 so downgoing oceanic crust and
// lithosphere subduct into the mantle at trenches rather than piling into self-choking mounds or overriding continents.
struct EdgeSubductionSinkPacket {
    double rawSubductedBasaltMassKilograms = 0.0;
    double rawSubductedVeneerFelsicMassKilograms = 0.0;
    double rawOffscrapedVeneerFelsicMassKilograms = 0.0;
    double rawSubductedKeelVolumeCubicMeters = 0.0;
    double rawOffscrapedKeelVolumeCubicMeters = 0.0;
    double rawSubductedSurfaceIronMassKilograms = 0.0;
    double subductedAreaSquareMeters = 0.0;
    double effectiveLateralSweptAreaSquareMeters = 0.0;
    std::int8_t subductingEndSign = 0; // +1 = firstCell subducts, -1 = secondCell subducts, 0 = inactive
};

} // namespace derivean::simulation::columnTectonics
