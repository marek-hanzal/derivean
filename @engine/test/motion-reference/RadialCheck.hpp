#pragma once
#include "Site.hpp"
#include "hydrostatic/schema/RadialSolution.hpp"
#include "initial-reference/Profile.hpp"

namespace derivean::engine::test::motionReference {
using simulation::hydrostatic::RadialSolution;
using simulation::test::initialReference::Profile;

[[nodiscard]] Profile checkRadialConvergence();
void describeRadial(const RadialSolution& solution, const Profile& reference);
[[nodiscard]] Profile equalVolumeProfile(const RadialSolution& solution);
[[nodiscard]] Vector3Double radialAcceleration(const Profile& profile, Vector3Double position);
} // namespace derivean::engine::test::motionReference
