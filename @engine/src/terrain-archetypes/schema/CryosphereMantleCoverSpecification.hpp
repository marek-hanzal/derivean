#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Declarative parameters for Layer 4 cryosphere snowpack, frost, and compacted blue glacial ice mantles.
struct CryosphereMantleCoverSpecification {
    double coverWeight = 0.0;
    glm::vec3 snowAlbedoLinear = surfaceExplorer::alpineFineSnowpackAlbedoRgb;
    glm::vec3 compactedIceAlbedoLinear = surfaceExplorer::compactedGlacialBlueIceAlbedoRgb;
    float compactedIceWeight = 0.0f;
    float snowRoughness = surfaceExplorer::alpineFineSnowpackRoughness;
    float compactedIceRoughness = surfaceExplorer::compactedGlacialBlueIceRoughness;
    double classOverrideThreshold = 0.45;
    float compactedIceSecondaryThreshold = 0.12f;
    bool allowPrimaryIceClass = false;
    float primaryIceClassThreshold = 0.38f;
    std::uint8_t snowMatterClass = surfaceVolumetricTerrain::volumetricMatterSnowFirn;
    std::uint8_t compactedIceMatterClass = surfaceVolumetricTerrain::volumetricMatterGlacialBlueIce;
    std::uint8_t underlyingBedrockMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
};

} // namespace derivean::engine::terrainArchetypes::detail
