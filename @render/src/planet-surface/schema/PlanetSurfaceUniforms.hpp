#pragma once

#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "regional-surface-geometry/constant/RegionalSurfaceGeometry.hpp"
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
    glm::vec4 heatingPatchUp{};
    glm::vec4 heatingPatchOrigin{};
    glm::vec4 patchGeometry{}; // Width, half extent, reserved, columns per side.
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPatchColumnCount> patchColumns{}; // Emission and occupied top.
    glm::vec4 shearCarrierEmission{};
    std::array<SurfaceVoxelFace, maximumSurfaceVoxelFaces + maximumSurfaceShearFaces + maximumSurfaceDropFaces +
        maximumSurfaceStripFaces> voxelFaces{};
    glm::uvec4 regionalGeometry{}; // x: wall array offset in float4 words, y: vertical voxel layers per metre.
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPlanetRegionCount * regionalSurfacePlanesPerCell> regionalBoundaries{};
};

static_assert(sizeof(PlanetSurfaceUniforms) == 6816U);

} // namespace derivean::render::world
