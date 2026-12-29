#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Deterministic 3D micro-clutter instance record emitted by Layer 4 self-gated by ArchetypeLodContext.
struct ArchetypeInstanceRecord {
    core::Vector3Double positionMeters{0.0, 0.0, 0.0};
    core::Vector3Double normalUnit{0.0, 1.0, 0.0};
    float scaleMeters = 0.0f;
    float yawRadians = 0.0f;
    std::uint16_t categoryCode = 0U;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    std::uint64_t deterministicSeed = 0U;

    bool operator==(const ArchetypeInstanceRecord&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
