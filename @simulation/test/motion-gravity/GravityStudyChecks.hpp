#pragma once
#include "SimulationTestSupport.hpp"
#include "motion-gravity/GravityStudy.hpp"

namespace derivean::simulation::test::motionGravityStudy {
inline void checkZeroForceReference(int& failures, const gravity::GravityMechanics& isolated) {
    const auto identical = comparisonErrors(isolated, isolated);
    requireSimulationCondition(failures,
                               identical.unscaledVolumes == 1 && identical.maximumUnscaledForceNewtons == 0 &&
                                   identical.maximumUnscaledTorqueNewtonMeters == 0,
                               "Matching isolated loads have zero absolute force and torque errors");
    auto changed = isolated;
    auto& volume = changed.volumes.front();
    volume.torqueAboutCentroidNewtonMeters = {0, 0, 7};
    const auto torque = comparisonErrors(changed, isolated);
    requireSimulationCondition(failures,
                               torque.unscaledVolumes == 1 && torque.maximumUnscaledForceNewtons == 0 &&
                                   torque.maximumUnscaledTorqueNewtonMeters == 7,
                               "A 7 N m torque discrepancy remains visible at zero reference and measured force");
    volume.forceNewtons = {0, 0, 5};
    const auto both = comparisonErrors(changed, isolated);
    requireSimulationCondition(failures,
                               both.unscaledVolumes == 1 && both.maximumUnscaledForceNewtons == 5 &&
                                   both.maximumUnscaledTorqueNewtonMeters == 7 &&
                                   both.maximumAccelerationMetersPerSecondSquared == 5,
                               "A 1 kg isolated body reports errors of 5 N, 7 N m and 5 m/s^2 against zero loads");

    auto loaded = isolated;
    loaded.volumes.front().forceNewtons = {0, 0, 4};
    const auto scaled = comparisonErrors(changed, loaded);
    requireSimulationCondition(failures, scaled.unscaledVolumes == 0 && scaled.maximumRelativeForce == 0.25,
                               "A 5 N force against 4 N has relative error 0.25");
    // The longest centroid arm is sqrt(11)/4 m. Allow rounding of the norm and division.
    requireSimulationNear(failures, "4 N reference, 7 N m torque discrepancy on unit axes", scaled.maximumScaledTorque,
                          7 / std::sqrt(11.0), 2e-15, "scaled");
}
} // namespace derivean::simulation::test::motionGravityStudy
