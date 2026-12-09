#pragma once

namespace derivean::simulation::crackNeighborOpening {

struct CrackNeighborPreload {
    double stiffnessNewtonsPerMeter;
    double placementForceNewtons;
    double freePeakTensionPascals;
    double tensileLimitPascals;
    double cutAreaSquareMeters;
    double singleFaceEnergyJoulesPerSquareMeter;
};

} // namespace derivean::simulation::crackNeighborOpening
