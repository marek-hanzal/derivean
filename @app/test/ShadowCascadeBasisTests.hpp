#pragma once

#include <glm/vec3.hpp>

#include <array>

namespace derivean::application::test {

// The audited azimuth at 62.7665018 degrees elevation, with the two
// directions separated by approximately 0.000055 degrees.
inline constexpr std::array<glm::vec3, 2> shadowBasisBoundaryDirections{{
    {0.000001f, 0.88914876f, 0.45761828f},
    {0.000001f, 0.88914920f, 0.45761742f},
}};

bool verifyShadowCascadeBasis();

} // namespace derivean::application::test
