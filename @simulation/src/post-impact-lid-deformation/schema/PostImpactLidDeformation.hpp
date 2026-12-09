#pragma once

#include "shear-fracture/schema/CoupledShearReading.hpp"

#include <cstddef>

namespace derivean::simulation::postImpact {

struct PostImpactLidDeformation {
    std::size_t edgeIndex;
    double sharedSolidDepthMeters = 0.0;
    double freeVerticalOffsetMeters = 0.0;
    shearFracture::CoupledShearReading contact{};

    bool operator==(const PostImpactLidDeformation&) const = default;
};

} // namespace derivean::simulation::postImpact
