#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

// Per-vertex 3D volumetric terrain mesh output ready for compact 48-byte GPU vertex packing and unified Jolt collision.
// Fields are packed with zero implicit padding bytes for deterministic bitwise comparisons.
struct VolumetricTerrainVertex {
    glm::vec3 positionChartMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 unitNormal{0.0f, 1.0f, 0.0f};
    glm::vec3 linearAlbedoRgb{0.18f, 0.16f, 0.14f};
    float surfaceTemperatureKelvin = 288.0f;
    float bakedVolumetricOcclusion = 1.0f;
    float roughness = 0.86f;
    float wetness = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    float secondaryMatterBlend = 0.0f;
    float stratigraphicHeightOffsetMeters = 0.0f;
    float fractureProximity = 0.0f;
    float layerHardness = 0.5f;
    float mantleCoverWeight = 0.0f;
    std::uint8_t primaryMatterClass = volumetricMatterIgneousGranite;
    std::uint8_t secondaryMatterClass = volumetricMatterIgneousGranite;
    std::uint8_t dominantHorizonIndex = 0U;
    bool authoritativeMoltenPlate = false;
};

static_assert(sizeof(VolumetricTerrainVertex) == 80U);

} // namespace derivean::engine::surfaceVolumetricTerrain
