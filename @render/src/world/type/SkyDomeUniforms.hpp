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
    glm::vec4 atmosphereAndExposure{0.0f, 0.94f, 0.0f, 1.0f};        // x = atmosphericColumnScale, y = toneMapExposure, z = isOrbitalGlobeView [0/1], w = enableSunDisc [0/1]
    glm::vec4 skyAmbientIrradiance{0.0f, 0.0f, 0.0f, 0.0f};          // rgb = zenith hemisphere sky fill for submerged bulk scatter (#127)
    glm::vec4 sunDirectIrradiance{0.0f, 0.0f, 0.0f, 0.0f};           // rgb = Beer-Lambert direct solar irradiance for submerged bulk scatter (#127)
};
static_assert(sizeof(SkyDomeUniforms) == 176U);

} // namespace derivean::render::world
