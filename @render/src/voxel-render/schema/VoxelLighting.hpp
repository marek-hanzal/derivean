#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::render {
struct VoxelLighting {
    double irradianceWattsPerSquareMeter = 600000;
    world::Vector3Double towardLight{-1, 0, 0};
    double halfResponseWattsPerSquareMeterSteradian = 100000;
};
} // namespace derivean::render
