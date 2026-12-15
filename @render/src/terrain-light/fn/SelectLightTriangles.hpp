#pragma once
#include "material-geometry/schema/SpaceBox.hpp"
#include "terrain-light/schema/LightSurface.hpp"
#include "voxel-render/schema/VoxelPassLighting.hpp"
#include <span>

namespace derivean::render {
void selectLightTriangles(VoxelPassLighting& lighting, std::span<const LightSurface> surfaces,
                          world::Vector3Double originMeters, world::SpaceBox receivers);
} // namespace derivean::render
