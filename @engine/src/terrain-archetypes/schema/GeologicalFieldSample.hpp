#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/constant/GeologicalVolumeStackConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Complete 3D geological field evaluation emitted by the 5-pass VolumeStack pipeline:
// signedDistanceMeters < 0 inside solid rock or surficial mantle, > 0 in open air (true multi-valued 3D SDF).
struct GeologicalFieldSample {
    double signedDistanceMeters = 0.0;
    double stratigraphicHeightMeters = 0.0;
    float layerHardness = 0.5f;
    float layerBrittleness = 0.5f;
    float fractureProximity = 0.0f;
    float mantleCoverWeight = 0.0f;
    std::uint8_t surficialDepositKind = surficialDepositKindNone;
    std::uint8_t dominantHorizonIndex = 0U;
    std::uint8_t primaryMatterClass = 0U;
    std::uint8_t secondaryMatterClass = 0U;
    float secondaryMatterBlend = 0.0f;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float wetness = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);

    bool operator==(const GeologicalFieldSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
