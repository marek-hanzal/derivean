#pragma once

namespace derivean::simulation::rigidBond {

// With a common acceleration and no external load on the follower, the bond supplies its entire force.
[[nodiscard]] constexpr double computeRigidBondForceNewtons(double appliedForceNewtons,
    double drivenMassKilograms, double followerMassKilograms) noexcept {
    return appliedForceNewtons * (followerMassKilograms / (drivenMassKilograms + followerMassKilograms));
}

} // namespace derivean::simulation::rigidBond
