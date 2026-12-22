#pragma once

namespace derivean::simulation::columnAeolian {

// Signed silicate constituent and crustal internal energy transfer across one Voronoi edge (+ = first -> second).
struct EdgeAeolianTransfer {
    double basaltMassKilograms = 0.0;
    double felsicMassKilograms = 0.0;
    double crustInternalEnergyJoules = 0.0;
};

} // namespace derivean::simulation::columnAeolian
