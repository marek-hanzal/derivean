#pragma once

#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"

#include <cstdint>

namespace derivean::render {

// Owns the 64x64x4 RGBA32F GPU coastal bathymetry, marine/freshwater velocity, estuarine plume, and inland fetch array texture.
class WaterFlowGpu {
public:
    bool init(GpuContext& gpu);
    void sync(SDL_GPUDevice* device, SDL_GPUCopyPass* copy, const derivean::Frame& frame);
    void reset(SDL_GPUDevice* device);
    void destroy(SDL_GPUDevice* device);

    [[nodiscard]] SDL_GPUTexture* texture() const noexcept { return flowTex_; }
    [[nodiscard]] const derivean::water::WaterFlowGrid& grid() const noexcept { return grid_; }
    [[nodiscard]] bool active() const noexcept {
        return flowTex_ != nullptr && grid_.size > 0
            && grid_.bedDepth.size() == size_t(grid_.size) * size_t(grid_.size);
    }

private:
    SDL_GPUTexture* flowTex_{};
    SDL_GPUTransferBuffer* staging_{};
    uint32_t stagingCap_{};
    std::vector<float> packed_;
    derivean::water::WaterFlowGrid grid_{};
    uint64_t uploadedVersion_{0};
};

} // namespace derivean::render
