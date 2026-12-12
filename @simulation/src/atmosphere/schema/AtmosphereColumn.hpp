#pragma once

#include "math/schema/Vector3Double.hpp"

#include <array>
#include <cstddef>

namespace derivean::simulation::atmosphere {

enum Gas : std::size_t {
    molecularHydrogen,
    water,
    carbonMonoxide,
    carbonDioxide,
    molecularNitrogen,
    molecularOxygen,
    gasCount
};

inline constexpr std::array gasNames{"molecularHydrogen", "water",          "carbonMonoxide", "carbonDioxide",
                                     "molecularNitrogen", "molecularOxygen"};
static_assert(gasNames.size() == gasCount);

struct AtmosphereColumn {
    std::array<double, gasCount> gasMoles{};
    math::Vector3Double momentumKilogramMetersPerSecond{};
};

} // namespace derivean::simulation::atmosphere
