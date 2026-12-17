#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceFlowPatch {

// Strictly world-fixed, non-periodic 3D Voronoi convective crustal-plate sample cached per tile cell.
struct ConvectivePlateSample {
    float riftWeight = 0.0f;
    float criticalCrustFactor = 1.0f;
};

// Evaluates a strictly non-periodic, world-fixed 3D Voronoi cellular convection plate and rift network on the sphere
// (SplitMix64 jittered 3D Voronoi sites with multi-octave non-periodic hash domain warp and exact tangent-plane
// bisector surface distance). Depends solely on world-space sphere coordinates so tile, domain, and cube-face seams
// match seamlessly with zero periodic plaid or grid alignment.
[[nodiscard]] ConvectivePlateSample evaluateWorldConvectivePlateField(glm::dvec3 unitDirection,
                                                                      double planetRadiusMeters) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
