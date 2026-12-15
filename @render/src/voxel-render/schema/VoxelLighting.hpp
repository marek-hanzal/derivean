#pragma once
#include "world-vector/schema/Vector3Double.hpp"

namespace derivean::render {
struct VoxelLighting {
    double irradianceWattsPerSquareMeter = 0;
    world::Vector3Double towardLight{-1, 0, 0};
    double halfResponseWattsPerSquareMeterSteradian = 100000;
    double distanceMeters = 0;
    bool occluded = false;
    double reflectionExposure = 1;
    bool emissionOnly = false;
    bool shadowResolvedLocally = false;
};
} // namespace derivean::render
