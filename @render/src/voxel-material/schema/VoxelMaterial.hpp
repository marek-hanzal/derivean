#pragma once
#include "voxel-material/schema/VoxelMaterialTexture.hpp"
#include <cstdint>

namespace derivean::render {
struct VoxelMaterial {
    VoxelMaterialTexture texture;
    // Stable diagnostic identifier of the eight uploaded channel values.
    std::uint64_t textureIdentifier;
    std::uint32_t component;
    std::uint32_t sourcePoint;
    double temperatureKelvin;
    double liquidVolumeFraction;
};
} // namespace derivean::render
