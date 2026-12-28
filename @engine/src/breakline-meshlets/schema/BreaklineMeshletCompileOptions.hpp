#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/MeshletBoundaryStitchSpecification.hpp"

namespace derivean::engine::breaklineMeshlets {

// Configuration controlling Band B breakline detection, Garland and Heckbert (1997) quadric simplification error
// ceiling, and watertight border stitching.
struct BreaklineMeshletCompileOptions {
    double maximumQuadricErrorSquareMeters = 0.04;
    double minimumTriangleRetentionFraction = 0.04;
    double steepWallSlopeGradientThreshold = 0.55;
    double breaklineSlopeBreakThreshold = 0.25;
    double ridgeProfileCurvatureThreshold = 0.025;
    double talwegProfileCurvatureThreshold = 0.025;
    double shearDiscontinuityStepThresholdMeters = 1.5;
    double drainageAccumulationThresholdSquareMeters = 5000.0;
    double breaklineQuadricPenaltyWeight = defaultBreaklineQuadricPenaltyWeight;
    double maximumBreaklineSnapFraction = maximumSafeBreaklineSnapFraction;
    MeshletBoundaryStitchSpecification boundaryStitch{};
};

} // namespace derivean::engine::breaklineMeshlets
