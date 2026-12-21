#pragma once

namespace derivean::simulation::crustalImpacts {

// Precomputed per-band tile-space culling thresholds shared between per-vertex and region-hoisted mesoscale evaluators.
struct MesoscaleBandTileMetrics {
    double inverseResolution = 0.0;
    double minimumDiameterMeters = 0.0;
    double maximumDiameterMeters = 0.0;
    double saturationFluence = 0.0;
    double inverseMinimumDiameterSquared = 0.0;
    double inverseDiameterSquaredSpan = 0.0;
    double inverseConservativeTileWidth = 0.0;
    double circularTileRadiusCoefficientSquared = 0.0;
    double bandMaximumTileSpanSquared = 0.0;
};

} // namespace derivean::simulation::crustalImpacts
