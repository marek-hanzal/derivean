#pragma once
#include "gravity-slender/schema/SlenderAxis.hpp"

namespace derivean::simulation::gravity::slender {
// Separation coordinates use the two edge directions and their common unit normal.
struct Crossing {
    SlenderAxis first;
    SlenderAxis second;
    world::Vector3Double separationMeters;
    world::Vector3Double normal;
    world::Vector3Double firstOutward;
    world::Vector3Double secondOutward;
    double cosine;
    double sine;
};
} // namespace derivean::simulation::gravity::slender
