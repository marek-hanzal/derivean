#pragma once
#include "motion-gravity-kernel/schema/SourceGeometry.hpp"

namespace derivean::simulation::gravity::affine {
struct Interaction {
    double energyJoules{};
    Corners firstNewtons{};
    Corners secondNewtons{};
};
} // namespace derivean::simulation::gravity::affine
