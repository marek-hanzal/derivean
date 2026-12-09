#pragma once

#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 emissionRadiance;
    glm::vec4 worldEastAndGrainOffsetX;
    glm::vec4 worldUpAndGrainOffsetY;
    glm::vec4 worldSouthAndGrainOffsetZ;
    glm::ivec4 voxelGrainAnchor; // xyz: whole world metres, w: voxels per metre.
};

static_assert(sizeof(PlanetSurfaceUniforms) == 176U);

} // namespace derivean::render::world
