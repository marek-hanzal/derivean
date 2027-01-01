#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::render::proceduralPbrCache {

// Continuous, 100% data-driven physical surface parameter vector driving unified procedural PBR tile synthesis
// with zero material-class conditionals or hardcoded rock/soil/ice shader branches.
struct MaterialSurfaceRecipe {
    float grainSizeMeters = 0.08f;
    float beddingFrequencyPerMeter = 0.0f;
    float fractureDensity = 0.25f;
    float surfaceRoughnessBase = 0.78f;
    float porosity = 0.25f;
    glm::vec3 mineralogyTint{0.28f, 0.28f, 0.28f};
    float weatheringAge = 0.35f;
    float organicLitterFraction = 0.0f;
    float directionalDriftStrength = 0.0f;
    float reliefAmplitude = 0.55f;
    float albedoContrastAmplitude = 0.14f;
    float tileWorldSpanMeters = 4.0f;
    float moistureFraction = 0.0f;
    float crystalSparkleStrength = 0.0f;
    float heightBlendContrast = 0.18f;
    float crystallineMosaicStrength = 0.0f;
    float clastPackingStrength = 0.0f;
    float polygonalShrinkageStrength = 0.0f;
    float vesicularPoreStrength = 0.0f;
    std::uint32_t patternSeed = 1U;
};

} // namespace derivean::render::proceduralPbrCache
