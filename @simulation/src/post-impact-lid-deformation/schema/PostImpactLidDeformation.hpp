#pragma once

#include "shear-fracture/schema/CoupledShearReading.hpp"

#include <cstddef>

namespace derivean::simulation::postImpact {

struct PostImpactLidDeformation {
    std::array<std::size_t, shearFracture::maximumCoupledShearContacts> edgeIndices{};
    std::size_t contactCount = 0;
    std::size_t sharedRegionIndex = 0;
    double surroundingAreaSquareMeters = 0.0;
    shearFracture::CoupledShearReading shear{};
    std::array<std::array<double, 2>, shearFracture::maximumCoupledShearContacts> fractureDepthMeters{};

    bool operator==(const PostImpactLidDeformation&) const = default;
};

} // namespace derivean::simulation::postImpact
