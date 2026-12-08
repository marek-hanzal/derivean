#pragma once

#include "surface/geometry/type/SphereSurfaceFaceTransition.hpp"

#include <array>

namespace derivean::simulation::surface {

inline constexpr std::array<std::array<SphereSurfaceFaceTransition, 4>, 6> kSphereSurfaceFaceTransitions{{
    // Columns are MinimumU, MaximumU, MinimumV, MaximumV.
    {{{3, SphereSurfaceFaceSide::MaximumU, false}, {1, SphereSurfaceFaceSide::MinimumU, false},
      {5, SphereSurfaceFaceSide::MaximumV, false}, {4, SphereSurfaceFaceSide::MinimumV, false}}},
    {{{0, SphereSurfaceFaceSide::MaximumU, false}, {2, SphereSurfaceFaceSide::MinimumU, false},
      {5, SphereSurfaceFaceSide::MaximumU, true}, {4, SphereSurfaceFaceSide::MaximumU, false}}},
    {{{1, SphereSurfaceFaceSide::MaximumU, false}, {3, SphereSurfaceFaceSide::MinimumU, false},
      {5, SphereSurfaceFaceSide::MinimumV, true}, {4, SphereSurfaceFaceSide::MaximumV, true}}},
    {{{2, SphereSurfaceFaceSide::MaximumU, false}, {0, SphereSurfaceFaceSide::MinimumU, false},
      {5, SphereSurfaceFaceSide::MinimumU, false}, {4, SphereSurfaceFaceSide::MinimumU, true}}},
    {{{3, SphereSurfaceFaceSide::MaximumV, true}, {1, SphereSurfaceFaceSide::MaximumV, false},
      {0, SphereSurfaceFaceSide::MaximumV, false}, {2, SphereSurfaceFaceSide::MaximumV, true}}},
    {{{3, SphereSurfaceFaceSide::MinimumV, false}, {1, SphereSurfaceFaceSide::MinimumV, true},
      {2, SphereSurfaceFaceSide::MinimumV, true}, {0, SphereSurfaceFaceSide::MinimumV, false}}},
}};

} // namespace derivean::simulation::surface
