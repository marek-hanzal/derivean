#pragma once

#include <vector>

namespace derivean::render::world {

// Intermediate periodic 512x512 procedural relief and material fields synthesized per geological detail layer
// before Scharr normal extraction, 8-direction horizon cavity occlusion, and Toksvig mipmap baking.
struct SurfaceDetailHeightField {
    std::vector<float> heightValues;
    std::vector<float> albedoModulationValues;
    std::vector<float> roughnessOffsetValues;
    std::vector<float> extraEdgeWearValues;
    std::vector<float> extraCreviceOcclusionValues;
    float normalReliefSlopeScale = 4.0f;
    float horizonHeightScaleTexels = 12.0f;
    float curvatureEdgeWearScale = 8.0f;
    bool preserveAbsoluteHeightRange = false;
};

} // namespace derivean::render::world
