#pragma once

namespace derivean::simulation::columnTectonics {

// Interleaved 64-byte raw transfer + reconstructed face scalar packet written by Fused Edge Pass 2 and read in
// Fused Cell Pass 3 & Pass 4 (packs faceFabric and faceDamage into existing cache-line padding).
struct alignas(64) EdgeRawTransferPacket {
    double rawBasaltMassKilograms = 0.0;
    double rawFelsicMassKilograms = 0.0;
    double rawSurfaceIronMassKilograms = 0.0;
    double rawKeelVolumeCubicMeters = 0.0;
    double rawSignedSpreadMassKilograms = 0.0;
    double faceFabric = 0.0;
    double faceDamage = 0.0;
};

} // namespace derivean::simulation::columnTectonics
