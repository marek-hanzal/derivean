#pragma once

#include "math/schema/Vector3Double.hpp"

namespace derivean::engine::globe {

struct GlobeRaycastHit {
    bool hasValidHit = false;
    simulation::math::Vector3Double unitDirection;
};

} // namespace derivean::engine::globe
