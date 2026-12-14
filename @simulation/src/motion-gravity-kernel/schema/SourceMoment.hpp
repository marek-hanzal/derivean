#pragma once
#include "motion-gravity-kernel/schema/SourceGeometry.hpp"

namespace derivean::simulation::gravity::affine {
struct SourceMoment {
    double inverseDistancePerMeter{};
    Corners derivativesPerSquareMeter{};
};
} // namespace derivean::simulation::gravity::affine
