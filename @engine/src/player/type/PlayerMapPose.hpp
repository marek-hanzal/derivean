#pragma once

#include "math/type/Vector3Double.hpp"

namespace derivean::engine::player {

struct PlayerMapPose {
    simulation::math::Vector3Double positionDirection;
    simulation::math::Vector3Double headingDirection;
};

} // namespace derivean::engine::player
