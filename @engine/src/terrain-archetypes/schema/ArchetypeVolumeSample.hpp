#pragma once

#include "terrain-archetypes/constant/ArchetypeConstants.hpp"

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes {

// Solid 3D volume channel sample emitted by Layer 3 (signedDistanceMeters < 0 inside solid, > 0 in air).
struct ArchetypeVolumeSample {
    double signedDistanceMeters = 0.0;
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = fallbackSurfaceRoughness;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    float moltenCrustWeight = 0.0f;
    float wetnessFraction = 0.0f;
    float snowCapThicknessMeters = 0.0f;
    float biogenicCarbonateFraction = 0.0f;
    std::uint8_t primaryMatterClass = 0U;
    std::uint8_t secondaryMatterClass = 0U;
    float secondaryMatterBlend = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    float snowIceCoverFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    float threeDimensionalDetailAmplitudeMeters = 0.0f;
    float fractureProximity = 0.0f;
    float mantleCoverWeight = 0.0f;
    std::uint8_t surficialDepositKind = 0U;
    bool isFallbackGrey = true;

    bool operator==(const ArchetypeVolumeSample&) const = default;
};

} // namespace derivean::engine::terrainArchetypes
