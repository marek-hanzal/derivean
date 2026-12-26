#pragma once

namespace derivean::render::world {

// Result of an exact-bisector periodic 2D Voronoi query at a normalized tile coordinate.
struct PeriodicDetailVoronoiSample {
    float nearestDistance = 0.0f;
    float edgeDistance = 0.0f;
    float offsetFromFeatureX = 0.0f;
    float offsetFromFeatureY = 0.0f;
    float facetElevation = 0.5f;
    float facetTiltX = 0.0f;
    float facetTiltY = 0.0f;
    float mineralTone = 0.5f;
    float variantScalar = 0.5f;
};

} // namespace derivean::render::world
