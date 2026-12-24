#pragma once

namespace derivean::simulation::columnTectonics {

// Intermediate per-column local Killing-invariant strain-rate components, orthographic scalar gradients, and active
// slab-pull inputs evaluated in the first pass of evaluateColumnDeformationField before nematic orientation assembly.
struct CellDeformationStencilSample {
    double signedConvergencePerSecond = 0.0;
    double deviatoricNormalDifferencePerSecond = 0.0;
    double deviatoricShearComponentPerSecond = 0.0;
    double cellDeviatoricShearPerSecond = 0.0;
    double elevationGradientEast = 0.0;
    double elevationGradientNorth = 0.0;
    double crustalThicknessGradientEast = 0.0;
    double crustalThicknessGradientNorth = 0.0;
    double felsicThicknessGradientEast = 0.0;
    double felsicThicknessGradientNorth = 0.0;
    double dimensionlessFabricGradientEast = 0.0;
    double dimensionlessFabricGradientNorth = 0.0;
    double slabPullForceNewtonsPerMeter = 0.0;
    double slabPullDirectionEast = 0.0;
    double slabPullDirectionNorth = 0.0;
};

} // namespace derivean::simulation::columnTectonics
