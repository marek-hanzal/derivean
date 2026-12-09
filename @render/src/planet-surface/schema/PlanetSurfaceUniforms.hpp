#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 emissionRadiance;
    glm::uvec4 surfaceGrid; // xy: origin in cells, z: cells per metre.
    glm::vec4 heatingPatchEast{};
    glm::vec4 heatingPatchSouth{};
    glm::vec4 westEmissionAndColumnWidth{};
    glm::vec4 eastEmission{};
};

static_assert(sizeof(PlanetSurfaceUniforms) == 192U);

} // namespace derivean::render::world
