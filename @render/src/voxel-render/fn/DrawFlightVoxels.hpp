#pragma once
#include "voxel-render/schema/VoxelLighting.hpp"
#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::engine::camera {
struct FlightView;
}

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
struct VoxelTerrain;

// The caller supplies the native geometry and the flight view of one published frame.
[[nodiscard]] bool drawFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                    SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                    const engine::camera::FlightView& view,
                                    const std::shared_ptr<const VoxelTerrain>& terrain, const VoxelLighting& lighting);
} // namespace derivean::render
