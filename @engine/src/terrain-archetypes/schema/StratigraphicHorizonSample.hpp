#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Output of Pass 2 (EvaluateStratigraphicHorizons3D): local mechanical competence, horizon index, data-driven mineral
// optics, and uneven physical sub-bedding phase at a warped 3D stratigraphic coordinate.
struct StratigraphicHorizonSample {
    float layerHardness = 0.5f;
    float layerBrittleness = 0.5f;
    std::uint8_t dominantHorizonIndex = 0U;
    std::uint8_t primaryMatterClass = 0U;
    std::uint8_t secondaryMatterClass = 0U;
    float secondaryMatterBlend = 0.0f;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float stratigraphicBandPhase = 0.5f;

    bool operator==(const StratigraphicHorizonSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
