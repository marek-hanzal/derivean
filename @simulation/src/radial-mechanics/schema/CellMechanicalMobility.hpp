#pragma once

namespace derivean::simulation::radialMechanics {

// Data-driven effective rheological mobility of one radial cell derived purely from its
// component liquid fractions and equation-of-state viscosity parameters (Costa et al. 2009; Love 1909).
struct CellMechanicalMobility {
    double liquidVolumeFraction = 0.0;
    double effectiveViscosityPascalSeconds = 0.0;
    double fluidMobilityFactor = 0.0;
    double tidalYieldFactor = 0.0;
};

} // namespace derivean::simulation::radialMechanics
