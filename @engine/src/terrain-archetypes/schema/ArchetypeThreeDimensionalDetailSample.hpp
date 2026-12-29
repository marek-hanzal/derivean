#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Band A true 3D Dual Contouring signed-distance perturbation and outward-normal-gated surface matter attribution.
struct ArchetypeThreeDimensionalDetailSample {
    double signedDistanceDeltaMeters = 0.0;
    bool hasMaterialOverride = false;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float wetnessFraction = 0.0f;
    float snowIceCoverFraction = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = 0U;
    std::uint8_t secondaryMatterClass = 0U;
    float secondaryMatterBlend = 0.0f;

    bool operator==(const ArchetypeThreeDimensionalDetailSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
