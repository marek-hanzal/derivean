#pragma once
#include "voxel-render/schema/VoxelLighting.hpp"
#include <SDL3/SDL_gpu.h>

namespace derivean::engine::camera {
struct FlightView;
}

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
struct FlightTerrain;

// Prepare before acquiring the desktop command buffer. Record the same terrain and view without
// another use of this device's terrain resources between the two calls.
[[nodiscard]] bool prepareFlightDraw(device::GraphicsDevice& graphics, unsigned widthPixels, unsigned heightPixels,
                                     const engine::camera::FlightView& view, const FlightTerrain& terrain,
                                     decltype(&SDL_CreateGPUTexture) createTexture = SDL_CreateGPUTexture);
[[nodiscard]] bool recordFlightDraw(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                    SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                    const engine::camera::FlightView& view, const FlightTerrain& terrain,
                                    const VoxelLighting& lighting);

// Record one already published snapshot. Only the caller may submit the frame and publish its identity.
[[nodiscard]] bool drawFlightTerrain(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                     SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                     const engine::camera::FlightView& view, const FlightTerrain& terrain,
                                     const VoxelLighting& lighting);
} // namespace derivean::render
