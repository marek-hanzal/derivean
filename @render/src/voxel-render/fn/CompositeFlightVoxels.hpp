#pragma once
#include "voxel-render/fn/DrawFlightVoxels.hpp"

namespace derivean::render {
struct FlightTerrain;
// Record once into the pass containing the opposite S01 boundary.
[[nodiscard]] bool recordFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                      SDL_GPURenderPass* pass, unsigned widthPixels, unsigned heightPixels,
                                      const engine::camera::FlightView& view, const FlightTerrain& terrain,
                                      const VoxelLighting& lighting);
} // namespace derivean::render
