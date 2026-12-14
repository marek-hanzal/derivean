#pragma once
#include "material-geometry/schema/ExactPosition.hpp"

namespace derivean::simulation::transfer::detail {
struct ExactContactBounds {
    world::ExactPosition lowerMeters;
    world::ExactPosition upperMeters;

    bool operator==(const ExactContactBounds&) const = default;
};
} // namespace derivean::simulation::transfer::detail
