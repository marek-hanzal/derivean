#pragma once

#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <array>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 emissionRadiance;
    glm::uvec4 surfaceGrid; // xy: origin in cells, z: cells per metre, w: voxel face pass.
    glm::vec4 heatingPatchEast{};
    glm::vec4 heatingPatchSouth{};
    glm::vec4 westEmissionAndColumnWidth{};
    glm::vec4 eastEmission{};
    glm::vec4 voxelColumnElevations{};
    glm::vec4 heatingPatchUp{};
    glm::vec4 heatingPatchOrigin{};
    std::array<SurfaceVoxelFace, 9> voxelFaces{};
};

static_assert(sizeof(PlanetSurfaceUniforms) == 528U);

} // namespace derivean::render::world
