#pragma once
#include "voxel-render/schema/VoxelLighting.hpp"
#include <SDL3/SDL_gpu.h>
#include <memory>

namespace derivean::engine::voxelView {
struct Projection;
}

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render {
struct VoxelTerrain;

// After clearing the target and before the interface. Submission remains with the caller.
// The projection and viewport must describe the same drawable view.
[[nodiscard]] bool drawVoxelTerrain(device::GraphicsDevice& graphics, SDL_GPUCommandBuffer* commands,
                                    SDL_GPUTexture* image, unsigned widthPixels, unsigned heightPixels,
                                    SDL_Rect viewport, const std::shared_ptr<const VoxelTerrain>& terrain,
                                    const engine::voxelView::Projection& projection, const VoxelLighting& lighting);
} // namespace derivean::render
