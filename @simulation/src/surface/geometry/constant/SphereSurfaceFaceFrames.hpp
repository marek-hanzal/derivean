#pragma once

#include "math/type/Vector3Double.hpp"

#include <array>

namespace derivean::simulation::surface {

inline constexpr std::array<std::array<math::Vector3Double, 3>, 6> kSphereSurfaceFaceFrames{{
#define SPHERE_SURFACE_FACE_AXES(normalX, normalY, normalZ, axisUX, axisUY, axisUZ, axisVX, axisVY, axisVZ) \
    {{{normalX, normalY, normalZ}, {axisUX, axisUY, axisUZ}, {axisVX, axisVY, axisVZ}}},
#include "surface/geometry/constant/SphereSurfaceFaceAxes.inc"
#undef SPHERE_SURFACE_FACE_AXES
}};

} // namespace derivean::simulation::surface
