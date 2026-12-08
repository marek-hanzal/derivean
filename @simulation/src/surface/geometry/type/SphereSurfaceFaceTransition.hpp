#pragma once

#include "surface/geometry/type/SphereSurfaceFaceSide.hpp"

namespace derivean::simulation::surface {

struct SphereSurfaceFaceTransition {
    std::uint32_t cubeFaceIndex;
    SphereSurfaceFaceSide incidentSide;
    bool reverseAlongSide;
};

} // namespace derivean::simulation::surface
