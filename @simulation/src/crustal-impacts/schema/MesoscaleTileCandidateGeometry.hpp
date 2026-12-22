#pragma once

#include "vector/schema/Vector3Double.hpp"

#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Candidate mesoscale crater geometry produced after tile-space and material-space culling in a cube-sphere tile slot.
struct MesoscaleTileCandidateGeometry {
    core::Vector3Double craterMaterialCenter{};
    double diameterMeters = 0.0;
    double impactAngleRadians = 0.0;
    double inverseDiameterSquared = 0.0;
    double maximumOuterRadiusMeters = 0.0;
    double maximumTileSpanSquared = 0.0;
    double pointMaximumMaterialChord = 0.0;
    std::uint64_t hashFourth = 0U;
    bool isGrazingAngle = false;
};

} // namespace derivean::simulation::crustalImpacts
