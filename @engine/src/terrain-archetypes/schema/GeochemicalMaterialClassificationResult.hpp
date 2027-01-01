#pragma once

#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

struct GeochemicalMaterialClassificationResult {
    std::uint8_t primaryMatterClass = surfaceExplorer::surfaceMatterClassIgneousGranite;
    std::uint8_t secondaryMatterClass = surfaceExplorer::surfaceMatterClassIgneousGranite;
    float secondaryMatterBlend = 0.0f;
    glm::vec3 linearAlbedoRgb{0.240f, 0.255f, 0.275f};
    float roughness = 0.70f;
    float metallic = 0.0f;
    bool overriddenFromBaseline = false;
};

} // namespace derivean::engine::terrainArchetypes
