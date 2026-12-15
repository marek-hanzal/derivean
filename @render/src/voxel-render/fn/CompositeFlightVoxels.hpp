#pragma once
#include "voxel-render/fn/DrawFlightVoxels.hpp"

namespace derivean::render {
struct FlightTerrain;
enum class FlightVoxelPass;
// The boundary stage records into the open S01 depth pass. The composite
// stage reads that completed target and records into the native color pass.
[[nodiscard]] bool recordFlightVoxels(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                      SDL_GPURenderPass* pass, FlightVoxelPass stage, unsigned widthPixels,
                                      unsigned heightPixels, const engine::camera::FlightView& view,
                                      const FlightTerrain& terrain, const VoxelLighting& lighting);
} // namespace derivean::render
