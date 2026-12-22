#pragma once

namespace derivean::simulation::columnTectonics {

// Interleaved raw transfer packet written by Fused Edge Pass 2 and read in Fused Cell Pass 3 & Pass 4.
struct alignas(32) EdgeRawTransferPacket {
    double rawBasaltMassKilograms = 0.0;
    double rawFelsicMassKilograms = 0.0;
    double rawSurfaceIronMassKilograms = 0.0;
    double rawKeelVolumeCubicMeters = 0.0;
    double rawSignedSpreadMassKilograms = 0.0;
};

} // namespace derivean::simulation::columnTectonics
