#pragma once

namespace derivean::simulation::columnErosion {

// Signed silicate constituent and crustal internal energy transfer across one Voronoi edge (+ = first -> second).
struct EdgeErosionTransfer {
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double crustInternalEnergyJoules = 0.0;
};

} // namespace derivean::simulation::columnErosion
