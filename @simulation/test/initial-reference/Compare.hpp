#pragma once
#include "initial-reference/Profile.hpp"

namespace derivean::simulation::test::initialReference {
void checkIsobars(int& failures, const Path& path);
void compareRadial(int& failures, const Path& path, const Profile& coarse, const Profile& fine,
                   initialPlanet::Parameters parameters);
} // namespace derivean::simulation::test::initialReference
