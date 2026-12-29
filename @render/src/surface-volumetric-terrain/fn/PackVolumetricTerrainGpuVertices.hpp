#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickMesh.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainGpuVertex.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainVertex.hpp"

#include <cstdint>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::render::world {

// Unpacked fields recovered from VolumetricTerrainGpuVertex for deterministic round-trip contract verification.
struct UnpackedVolumetricTerrainGpuVertex {
    glm::vec3 positionChartMeters{0.0f, 0.0f, 0.0f};
    glm::vec3 unitNormal{0.0f, 1.0f, 0.0f};
    glm::vec3 linearAlbedoRgb{0.0f, 0.0f, 0.0f};
    float surfaceTemperatureKelvin = 0.0f;
    float bakedVolumetricOcclusion = 1.0f;
    float roughness = 0.86f;
    float wetness = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    float stratigraphicHeightOffsetMeters = 0.0f;
    float fractureProximity = 0.0f;
    float layerHardness = 0.5f;
    float mantleCoverWeight = 0.0f;
    std::uint8_t primaryMatterClass = 0U;
    std::uint8_t secondaryMatterClass = 0U;
    float secondaryMatterBlend = 0.0f;
    bool authoritativeMoltenPlate = false;
};

// Lossless float32 octahedral encoding and decoding of chart-space 3D unit normals onto [-1, 1]^2
// (Cigolle et al. 2014, JCGT 3(2), section 2.2, Listings 1-2; docs/credits.md).
[[nodiscard]] glm::vec2 encodeOctahedralChartUnitNormal(glm::vec3 unitNormal) noexcept;
[[nodiscard]] glm::vec3 decodeOctahedralChartUnitNormal(glm::vec2 encodedNormal) noexcept;

[[nodiscard]] float packVolumetricTerrainMaterialWord(float bakedVolumetricOcclusion, std::uint8_t primaryMatterClass,
                                                      std::uint8_t secondaryMatterClass, float secondaryMatterBlend,
                                                      float stratigraphicBandPhase,
                                                      float waterContactProximity = 0.0f) noexcept;

[[nodiscard]] VolumetricTerrainGpuVertex packVolumetricTerrainGpuVertex(
    const engine::surfaceVolumetricTerrain::VolumetricTerrainVertex& sourceVertex) noexcept;

[[nodiscard]] UnpackedVolumetricTerrainGpuVertex unpackVolumetricTerrainGpuVertex(
    const VolumetricTerrainGpuVertex& packedVertex) noexcept;

// Packs one 16^3 volumetric brick mesh into compact 32-byte GPU vertices and 4-byte-padded 16-bit triangle indices.
// Returns false when a brick exceeds the 16-bit index vertex limit or contains out-of-range indices.
[[nodiscard]] bool packVolumetricTerrainBrickMesh(
    const engine::surfaceVolumetricTerrain::VolumetricTerrainBrickMesh& brickMesh,
    std::vector<VolumetricTerrainGpuVertex>& verticesOut, std::vector<std::uint16_t>& indicesOut,
    std::uint32_t& triangleIndexCountOut);

} // namespace derivean::render::world
