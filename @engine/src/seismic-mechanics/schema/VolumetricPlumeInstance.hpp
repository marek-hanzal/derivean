#pragma once

#include <cstdint>
#include <glm/vec3.hpp>

namespace derivean::engine::seismicMechanics {

enum class VolumetricPlumeKind : std::uint32_t {
    ImpactPlasmaAndCurtain = 0U,
    RockfallDustCloud = 1U,
    FissureDustAndVapor = 2U,
};

// Authoritative 3D volumetric plume descriptor consumed by the GPU 3D raymarched volumetric pass
// (zero 2D billboards/sprites; raymarched inside a world-aligned 3D bounding volume with D32_FLOAT soft depth clip).
struct VolumetricPlumeInstance {
    // Planet-centered 3D Cartesian origin [m] in double precision for sub-millimeter precision on 6,371 km worlds.
    glm::dvec3 worldCenterMeters{0.0, 0.0, 0.0};
    // Orthonormal local surface basis aligned to the planet tangent frame (for fissures, localEastUnit = strike axis).
    glm::dvec3 localUpUnit{0.0, 1.0, 0.0};
    glm::dvec3 localEastUnit{1.0, 0.0, 0.0};
    glm::dvec3 localSouthUnit{0.0, 0.0, 1.0};
    VolumetricPlumeKind plumeKind = VolumetricPlumeKind::ImpactPlasmaAndCurtain;
    float elapsedAgeSeconds = 0.0f;
    float totalLifetimeSeconds = 3.2f;
    float characteristicRadiusMeters = 12.0f;
    float characteristicHeightMeters = 18.0f;
    float peakTemperatureKelvin = 3000.0f;
    float surfaceGravityMetersPerSecondSquared = 9.81f;
    float atmosphericPressureScale = 0.0f;
    float dustDensityScale = 1.0f;
    // Strictly 0.0f on cold dry rock; > 0.0f only when authoritative emergent melt exists in a hot fissure.
    float emergentMeltGlowTemperatureKelvin = 0.0f;
    glm::vec3 dustMatteAlbedoRgb{0.14f, 0.13f, 0.12f};
    std::uint32_t randomSeed = 1U;
};

} // namespace derivean::engine::seismicMechanics
