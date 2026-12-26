#pragma once

#include "surface-volumetric-terrain/schema/VolumetricTerrainBrickKey.hpp"
#include "surface-volumetric-terrain/schema/VolumetricTerrainVertex.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::surfaceVolumetricTerrain {

// Extracted 3D volumetric mesh for one 16x16x16 brick in chart coordinates.
struct VolumetricTerrainBrickMesh {
    VolumetricTerrainBrickKey key{};
    std::vector<VolumetricTerrainVertex> vertices;
    std::vector<std::uint32_t> triangleIndices;
    float minimumElevationMeters = 0.0f;
    float maximumElevationMeters = 0.0f;
    bool empty = true;
    bool valid = false;
};

} // namespace derivean::engine::surfaceVolumetricTerrain
