#pragma once

#include "world/type/SimulationWorldState.hpp"
#include "world/type/SkyDomeUniforms.hpp"

#include <glm/mat4x4.hpp>
#include <glm/vec3.hpp>

namespace derivean::render::world {

// Computes camera-relative inverse view-projection, authoritative inertial celestial basis rotated
// by planetary spin phase (evaluatePlanetaryAstronomy), solar luminosity scale, and altitude-attenuated
// atmospheric column optical depth scale for SkyDome.vert/frag.
SkyDomeUniforms buildSkyDomeUniforms(
    const engine::world::SimulationWorldState& worldState,
    const glm::mat4& viewProjectionMatrix,
    const glm::vec3& cameraPositionMeters,
    const glm::vec3& shadingDirectionUnit,
    float toneMapExposure,
    bool isOrbitalGlobeView
) noexcept;

} // namespace derivean::render::world
