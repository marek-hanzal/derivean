#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::surfaceVolumetricTerrain {

// Per-point 3D volumetric stratigraphy and material classification output at chart point (east, elevation, south).
struct VolumetricTerrainMatterSample {
    double signedDistanceMeters = 1.0;
    std::uint8_t primaryMatterClass = volumetricMatterIgneousGranite;
    std::uint8_t secondaryMatterClass = volumetricMatterIgneousGranite;
    float secondaryMatterBlend = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    float stratigraphicHeightOffsetMeters = 0.0f;
    float fractureProximity = 0.0f;
    float layerHardness = 0.5f;
    float mantleCoverWeight = 0.0f;
    std::uint8_t dominantHorizonIndex = 0U;
    glm::vec3 mineralogyAlbedoRgb{0.18f, 0.16f, 0.14f};
    float surfaceTemperatureKelvin = 288.0f;
    float roughness = 0.86f;
    float wetness = 0.0f;
    bool authoritativeMoltenPlate = false;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
