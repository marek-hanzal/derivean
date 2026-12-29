#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// One fixed-layout stratigraphic horizon row extracted from authoritative column stratigraphy (ordered surface-down).
struct PreparedGeologicalHorizon {
    double horizonTopDepthMeters = 0.0;
    double thicknessMeters = 0.0;
    float hardness = 0.5f;
    float brittleness = 0.5f;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    std::uint8_t matterClass = 0U;
    std::uint8_t sourceHorizonIndex = 0U;
    float basalUnconformitySharpness = 0.0f;

    bool operator==(const PreparedGeologicalHorizon&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
