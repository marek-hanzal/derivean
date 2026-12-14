#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::simulation::gravity::slender {
struct Filament {
    world::Vector3Double midpointMeters;
    double halfLengthMeters;
};
} // namespace derivean::simulation::gravity::slender
