#pragma once

namespace derivean::simulation::columnTectonics::detail {

// Per-edge kinematic velocity projection and Killing-invariant strain-rate summary shared by Picard seeding & updates.
struct PlateEdgeKinematics {
    double velocityFromFirstMetersPerSecond = 0.0;
    double velocityFromSecondMetersPerSecond = 0.0;
    double edgeConvergenceMetersPerSecond = 0.0;
    double normalStrainRatePerSecond = 0.0;
    double strainRatePerSecond = 0.0;
};

} // namespace derivean::simulation::columnTectonics::detail
