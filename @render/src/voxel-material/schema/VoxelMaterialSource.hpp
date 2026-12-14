#pragma once
#include <cstdint>

namespace derivean::render {
struct VoxelMaterialSource {
    std::uint32_t component;
    std::uint32_t point;
    double temperatureKelvin;
    double liquidVolumeFraction;
};
} // namespace derivean::render
