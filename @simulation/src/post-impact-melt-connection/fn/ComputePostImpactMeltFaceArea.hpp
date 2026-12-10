#pragma once

#include <numeric>

namespace derivean::simulation::postImpact {

[[nodiscard]] inline double computePostImpactMeltFaceAreaSquareMeters(double surfaceEdgeLengthMeters,
                                                                      double radiusMeters, double shallowDepthMeters,
                                                                      double deepDepthMeters) noexcept {
    // The width varies linearly with radius, so the midpoint gives its mean across the face.
    const double midpointRadiusRatio = 1.0 - std::midpoint(shallowDepthMeters, deepDepthMeters) / radiusMeters;
    return surfaceEdgeLengthMeters * midpointRadiusRatio * (deepDepthMeters - shallowDepthMeters);
}

} // namespace derivean::simulation::postImpact
