#pragma once
#include "initial-reference/Isentrope.hpp"
#include "initial-reference/PressureIntegral.hpp"
#include <array>

namespace derivean::simulation::test::initialReference {
struct Path {
    Isentrope isentrope;
    std::array<double, 5> breaksPascals;
};

[[nodiscard]] Path pressurePath(initialPlanet::Parameters parameters);
[[nodiscard]] Profile fromCenter(const Path& path, double centralPressurePascals, unsigned resolution);
[[nodiscard]] Profile matchMass(const Path& path, double massKilograms, double maximumPressurePascals,
                                unsigned resolution);
} // namespace derivean::simulation::test::initialReference
