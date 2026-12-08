#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

// GPU uniform parameters for the physical Sun disc, optical-depth-gated Rayleigh/Mie sky dome,
// and sidereal starfield rotated into the inertial celestial frame.
struct alignas(16) SkyDomeUniforms {
    glm::mat4 cameraRelativeInverseViewProjection{1.0f};
    glm::vec4 sunDirectionAndSolarScale{0.4f, 0.85f, 0.35f, 1.0f};   // xyz = unit sun direction (local surface or ECEF), w = solarLuminosityScale
    glm::vec4 celestialBasisEastOrAxisX{1.0f, 0.0f, 0.0f, 0.0f};     // xyz = view-space +X transformed to inertial celestial frame
    glm::vec4 celestialBasisUpOrAxisY{0.0f, 1.0f, 0.0f, 0.0f};       // xyz = view-space +Y transformed to inertial celestial frame
    glm::vec4 celestialBasisSouthOrAxisZ{0.0f, 0.0f, 1.0f, 0.0f};    // xyz = view-space +Z transformed to inertial celestial frame
    glm::vec4 atmosphereAndExposure{0.0f, 0.94f, 0.0f, 1.0f};        // x = atmospheric density scale height [m], y = toneMapExposure, z = isOrbitalGlobeView [0/1], w = enableSunDisc [0/1]
    glm::vec4 skyAmbientIrradiance{0.0f, 0.0f, 0.0f, 0.0f};          // rgb = zenith hemisphere sky fill for submerged bulk scatter (#127)
    glm::vec4 sunDirectIrradiance{0.0f, 0.0f, 0.0f, 0.0f};           // rgb = direct solar irradiance
    glm::vec4 atmosphereObserverPositionAndRadius{0.0f};  // xyz = planet-centered observer [m] in render axes, w = planet radius [m]
    glm::vec4 atmosphericSunDirectionAndPressureScale{0.0f};  // xyz = geometric Sun direction, w = surface pressure relative to Earth
    glm::vec4 submergedSunDirection{0.0f, 1.0f, 0.0f, 0.0f};   // xyz = same apparent Sun direction as the local surface pass
};
static_assert(sizeof(SkyDomeUniforms) == 224U);

} // namespace derivean::render::world
