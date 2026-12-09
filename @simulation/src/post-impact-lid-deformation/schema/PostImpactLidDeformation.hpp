#pragma once

#include "shear-fracture/schema/CoupledShearReading.hpp"

#include <cstddef>

namespace derivean::simulation::postImpact {

struct PostImpactLidDeformation {
    std::array<std::size_t, 2> edgeIndices;
    std::size_t sharedRegionIndex;
    shearFracture::CoupledShearReading shear{};
    std::array<std::array<double, 2>, 2> fractureDepthMeters{};

    bool operator==(const PostImpactLidDeformation&) const = default;
};

} // namespace derivean::simulation::postImpact
