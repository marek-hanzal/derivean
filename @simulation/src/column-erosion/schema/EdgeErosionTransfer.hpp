#pragma once

namespace derivean::simulation::columnErosion {

// Unsigned donor->receiver silicate, enthalpy, and rock-cycle transfer across one Voronoi edge (directionSign:
// +1 = first -> second, -1 = second -> first, 0 = inactive).
struct EdgeErosionTransfer {
    double directionSign = 0.0;
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double crustInternalEnergyJoules = 0.0;
    double crustCarbonateCarbonDioxideMassKilograms = 0.0;
    double donorRemovedCoarseKilograms = 0.0;
    double donorRemovedFineKilograms = 0.0;
    double receiverAddedCoarseKilograms = 0.0;
    double receiverAddedFineKilograms = 0.0;
    double donorRemovedSoilKilograms = 0.0;
    double receiverAddedSoilKilograms = 0.0;
    double donorErodedRockDepthMeters = 0.0;
};

} // namespace derivean::simulation::columnErosion
