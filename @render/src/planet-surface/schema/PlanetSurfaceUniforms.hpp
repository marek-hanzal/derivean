#pragma once

#include "eclipse-light/schema/EclipseGeometry.hpp"
#include "post-impact-planet/constant/PostImpactPlanetResolution.hpp"
#include "surface-voxel-mesh/schema/SurfaceVoxelFace.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <glm/mat4x4.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::world {

struct alignas(16) PlanetSurfaceUniforms {
    glm::mat4 viewProjection;
    glm::vec4 eyeMetersAndRadius;
    glm::vec4 localSunAndCellsPerSide;
    glm::vec4 emissionRadianceAndSolarIrradianceScale;
    glm::uvec4 surfaceGrid; // xy: origin in cells, z: cells per metre, w: voxel face pass.
    glm::vec4 heatingPatchEast{};
    glm::vec4 heatingPatchSouth{};
    glm::vec4 heatingPatchUp{};
    glm::vec4 heatingPatchOrigin{};
    glm::vec4 patchGeometry{}; // Width, half extent, reserved, columns per side.
    std::array<glm::vec4, ::derivean::simulation::postImpact::postImpactPatchColumnCount> patchColumns{}; // Emission and occupied top.
    glm::vec4 liquidFixtureEmission{};
    std::array<SurfaceVoxelFace, maximumSurfaceVoxelFaces + maximumSurfaceShearFaces + maximumSurfaceDropFaces +
        maximumSurfaceStripFaces> voxelFaces{};
    glm::uvec4 regionalGeometry{}; // x: wall offset, y: solar shadow possible, z: mixed roofs, w: transition roofs. Offsets count float4 words.
    std::uint32_t voxelGridVisible = 0U;
    std::uint32_t firstFixtureFaceIndex = 0U;
    float fixtureLayersPerMeter = 0.0f;
    alignas(16) std::array<glm::vec4, maximumFixtureThermalCells> fixtureCellEmissions{};
    EclipseGeometry localEclipseGeometry{};
};

static_assert(offsetof(PlanetSurfaceUniforms, fixtureCellEmissions) == 2800U);
static_assert(offsetof(PlanetSurfaceUniforms, firstFixtureFaceIndex) == 2788U);
static_assert(offsetof(PlanetSurfaceUniforms, fixtureLayersPerMeter) == 2792U);
static_assert(offsetof(PlanetSurfaceUniforms, localEclipseGeometry) == 3056U);
static_assert(sizeof(PlanetSurfaceUniforms) == 3088U);

} // namespace derivean::render::world
