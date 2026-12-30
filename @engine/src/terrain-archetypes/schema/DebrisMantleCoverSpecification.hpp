#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Declarative parameters for Layer 4 gravitational debris cover (talus scree, moraine till, impact breccia).
struct DebrisMantleCoverSpecification {
    double coverWeight = 0.0;
    double albedoBlendScale = 1.0;
    glm::vec3 debrisAlbedoLinear{0.22f, 0.22f, 0.22f};
    float debrisRoughness = 0.90f;
    bool allowClassOverride = true;
    double classOverrideThreshold = 0.45;
    std::uint8_t debrisMatterClass = surfaceVolumetricTerrain::volumetricMatterTalusScree;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    bool useExplicitSecondaryBlend = false;
    float explicitSecondaryBlend = 0.35f;
    bool suppressSnowIceCover = false;
};

} // namespace derivean::engine::terrainArchetypes::detail
