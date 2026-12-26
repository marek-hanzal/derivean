#pragma once

namespace derivean::simulation::columnTectonics {

// Compact AoS scalar state packed in Cell Pass 1 so Edge Pass 2 TVD face reconstruction touches one cache line
// per upwind/downwind cell instead of five separate column vectors.
struct CellAdvectionScalars {
    double basaltThicknessMeters = 0.0;
    double felsicThicknessMeters = 0.0;
    double cratonicKeelThicknessMeters = 0.0;
    double lithosphereFabric = 0.0;
    double brittleDamage = 0.0;
};

} // namespace derivean::simulation::columnTectonics
