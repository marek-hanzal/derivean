#pragma once

namespace derivean::simulation::columnAtmosphere {

// Mass changes produced during one coupled surface-vapor Dalton phase equilibration iteration.
struct VaporPhaseEquilibriumDelta {
    double condensedWaterMassChangeKilograms = 0.0;
    double condensedSilicateRainMassKilograms = 0.0;
    double vaporizedSilicateMassKilograms = 0.0;
    double withdrawnSpatialWaterMassKilograms = 0.0;
    bool crustBasaltMassChanged = false;
};

} // namespace derivean::simulation::columnAtmosphere
