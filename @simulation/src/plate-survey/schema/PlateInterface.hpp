#pragma once

#include "mantle-flow/schema/MantleEdge.hpp"
#include "plate-contact/schema/PlateContactGeometry.hpp"
#include "plate-contact/schema/PlateContactMotion.hpp"

namespace derivean::simulation::planet {

// Relative velocity of the two material frames at a single surface position.
// This is independent of the direction of mass crossing the fixed grid face.
struct PlateInterface {
    MantleEdge edge;
    PlateContactGeometry geometry;
    PlateContactMotion motion;

    bool operator==(const PlateInterface&) const = default;
};

} // namespace derivean::simulation::planet
