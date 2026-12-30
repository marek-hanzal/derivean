#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Declarative parameters for Layer 4 biosphere groundcover (moss, meadow, woodland canopy, arid scrub) with optional
// data-driven barren mineral fallback when vegetation carbon is absent.
struct BiosphereMantleCoverSpecification {
    double coverWeight = 0.0;
    double albedoBlendScale = 1.0;
    double vegetationSupplyFraction = 0.0;
    bool useBarrenFallbackBlend = false;
    glm::vec3 vegetatedAlbedoLinear{0.08f, 0.14f, 0.05f};
    glm::vec3 barrenFallbackAlbedoLinear{0.42f, 0.38f, 0.30f};
    float vegetatedRoughness = surfaceExplorer::vegetationGroundcoverRoughness;
    float barrenFallbackRoughness = 0.88f;
    float wetnessContribution = 0.0f;
    bool assignWetnessDirectly = false;
    bool allowClassOverride = true;
    double classOverrideThreshold = 0.45;
    double vegetatedClassThreshold = 0.45;
    std::uint8_t vegetatedMatterClass = surfaceVolumetricTerrain::volumetricMatterOrganicTurfMoss;
    std::uint8_t vegetatedSecondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
    std::uint8_t barrenMatterClass = surfaceVolumetricTerrain::volumetricMatterSandAeolian;
    std::uint8_t barrenSecondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterTalusScree;
    bool useExplicitSecondaryBlend = false;
    float explicitSecondaryBlend = 0.30f;
};

} // namespace derivean::engine::terrainArchetypes::detail
