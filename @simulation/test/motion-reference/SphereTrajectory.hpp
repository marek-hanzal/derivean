#pragma once
#include "motion-reference/SphereInventory.hpp"
#include "motion-reference/SphereReading.hpp"

namespace derivean::simulation::test::motionReference {
struct SphereSample {
    motion::MotionResult state;
    SphereReading reading;
};

using SphereTrajectory = std::vector<SphereSample>;
SphereTrajectory followSphere(const SphereInventory& inventory, double maximumSubstepSeconds, unsigned intervals);
double longestSubstepSeconds(const SphereTrajectory& trajectory);
void checkSphereProfiles(const SphereTrajectory& trajectory, const SphereInventory& inventory);
void checkSphere(const SphereTrajectory& trajectory, const SphereInventory& inventory);
void compareTrajectories(const SphereTrajectory& original, const SphereTrajectory& other, bool translated);
} // namespace derivean::simulation::test::motionReference
