#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"

#include <array>

namespace derivean::simulation::postImpact {

struct PostImpactLidTransport {
    std::array<double, postImpactPlanetRegionCount> substrateVolumeChangeCubicMetersPerSquareMeter{};

    bool operator==(const PostImpactLidTransport&) const = default;
};

} // namespace derivean::simulation::postImpact
