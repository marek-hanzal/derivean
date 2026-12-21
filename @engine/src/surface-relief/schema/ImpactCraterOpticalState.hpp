#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::surfaceExplorer {

// Associative crater optical channel accumulator shared between committed planetary craters and live Day-Time bolide
// craters so overlapping planetary + live craters apply the nonlinear matte albedo overlay once from pre-crater albedo,
// while smoothly preserving local-flow / magma-crust overlay blends across patch boundaries (zero binary RGB seam).
struct ImpactCraterOpticalState {
    glm::vec3 baseMatteAlbedoRgb{0.14f, 0.125f, 0.105f};
    glm::vec3 overlayAlbedoRgb{0.0f, 0.0f, 0.0f};
    double excavationDepthMeters = 0.0;
    double wallTalusFraction = 0.0;
    double ejectaThicknessMeters = 0.0;
    double ejectaRayIntensity = 0.0;
    double brecciaDamageBoost = 0.0;
    double boulderCoverage = 0.0;
    double regolithRoughnessVariation = 0.0;
    float overlayBlendWeight = 0.0f;
    bool active = false;
};

} // namespace derivean::engine::surfaceExplorer
