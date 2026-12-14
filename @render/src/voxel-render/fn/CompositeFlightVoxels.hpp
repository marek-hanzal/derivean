#pragma once
#include "voxel-render/fn/DrawFlightVoxels.hpp"

namespace derivean::render {
// Requires the exterior and its D32 depth from the same view to have completed on this command buffer.
[[nodiscard]] bool compositeFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                         SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                         const engine::camera::FlightView& view,
                                         const std::shared_ptr<const VoxelTerrain>& terrain,
                                         const VoxelLighting& lighting);
} // namespace derivean::render
