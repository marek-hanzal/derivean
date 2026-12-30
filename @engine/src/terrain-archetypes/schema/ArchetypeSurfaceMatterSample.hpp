#pragma once

#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

// Canonical unified surface matter and optical projection output shared by Band A, Band B, and Band C across all
// regional land archetypes (replacing per-archetype *MatterResult duplicates).
struct ArchetypeSurfaceMatterSample {
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = defaultSolidCrustRoughness;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    float wetnessFraction = 0.0f;
    float snowIceCoverFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    float secondaryMatterBlend = 0.0f;
};

} // namespace derivean::engine::terrainArchetypes::detail
