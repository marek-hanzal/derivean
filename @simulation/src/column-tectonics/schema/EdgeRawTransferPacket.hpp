#pragma once

#include <cstdint>

namespace derivean::simulation::columnTectonics {

// Exact 64-byte (one cache line) raw transfer and TVD face scalar packet written contiguously by Edge Pass 2 and read
// alone by Cell Pass 3 (directionSign packs into the trailing 8-byte padding with zero size increase).
struct alignas(64) EdgeRawTransferPacket {
    double rawBasaltMassKilograms = 0.0;
    double rawFelsicMassKilograms = 0.0;
    double rawSurfaceIronMassKilograms = 0.0;
    double rawKeelVolumeCubicMeters = 0.0;
    double rawSignedSpreadMassKilograms = 0.0;
    double faceFabric = 0.0;
    double faceDamage = 0.0;
    std::int8_t directionSign = 0; // +1 = first->second, -1 = second->first, 0 = stationary
};

} // namespace derivean::simulation::columnTectonics
