#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainVertex.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

// Extracted 3D volumetric mesh for one 16x16x16 brick in chart coordinates.
// Vertices [0 .. surfaceVertexCount) and indices [0 .. surfaceTriangleIndexCount) are the extracted Dual Contouring
// surface; any trailing entries are vertical downward perimeter skirts appended for gap-free rendering.
struct VolumetricTerrainBrickMesh {
    VolumetricTerrainBrickKey key{};
    std::vector<VolumetricTerrainVertex> vertices;
    std::vector<std::uint32_t> triangleIndices;
    std::uint32_t surfaceVertexCount = 0U;
    std::uint32_t surfaceTriangleIndexCount = 0U;
    float minimumElevationMeters = 0.0f;
    float maximumElevationMeters = 0.0f;
    bool empty = true;
    bool valid = false;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
