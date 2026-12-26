#pragma once

namespace derivean::render::world {

// Deterministic per-cell feature point and cleavage facet attributes for periodic 2D Voronoi geological synthesis.
struct PeriodicVoronoiCell {
    float featureOffsetX = 0.5f;
    float featureOffsetY = 0.5f;
    float facetElevation = 0.5f;
    float facetTiltX = 0.0f;
    float facetTiltY = 0.0f;
    float mineralTone = 0.5f;
    float variantScalar = 0.5f;
};

} // namespace derivean::render::world
