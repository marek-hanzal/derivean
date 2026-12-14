#pragma once
#include "gravity/schema/GravityField.hpp"
#include "gravity/schema/VolumeGravity.hpp"

namespace derivean::simulation::gravity {
struct GravityMechanics {
    GravityView field;
    std::vector<VolumeGravity> volumes; // Same point order as field->fields->extents.
    double potentialEnergyJoules;       // Includes each self energy and each unordered pair once.
};
} // namespace derivean::simulation::gravity
