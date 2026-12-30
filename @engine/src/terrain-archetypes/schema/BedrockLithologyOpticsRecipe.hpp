#pragma once

#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Data-driven optical endpoint palette and banding parameters for uniform bedrock lithology projection.
struct BedrockLithologyOpticsRecipe {
    glm::vec3 felsicAlbedoLinear{0.24f, 0.25f, 0.28f};
    glm::vec3 maficAlbedoLinear{0.11f, 0.12f, 0.14f};
    glm::vec3 carbonateAlbedoLinear{0.46f, 0.44f, 0.40f};
    float bandContrastBase = 0.86f;
    float bandContrastAmplitude = 0.28f;
    float slopeDarkeningFloor = 0.80f;
    float slopeDarkeningRange = 0.20f;
    float baseRoughness = 0.87f;
    float bandRoughnessAmplitude = 0.04f;
};

} // namespace derivean::engine::terrainArchetypes::detail
