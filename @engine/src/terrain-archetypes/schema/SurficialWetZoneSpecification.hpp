#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Declarative parameters for Layer 4 surficial wet zones (recessed channels, damp cobble bars, pools, aerated foam).
struct SurficialWetZoneSpecification {
    double coverWeight = 0.0;
    glm::vec3 surfaceAlbedoLinear{0.06f, 0.16f, 0.16f};
    float targetRoughness = 0.10f;
    float targetWetnessFraction = 1.0f;
    bool useMaximumWetness = false;
    bool overrideMatterClasses = false;
    double classOverrideThreshold = 0.45;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterTalusScree;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSoilClayLoam;
    float secondaryMatterBlend = 0.20f;
};

} // namespace derivean::engine::terrainArchetypes::detail
