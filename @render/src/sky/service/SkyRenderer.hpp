#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <cstdint>

namespace derivean::render {

// Renders the clear sky dome, Sun disc, Moon disc (phases + lunar eclipse), 8K Gaia Milky Way,
// 9,096 BSC5 stars, and 3D volumetric OVATION Prime thermospheric dipole Aurora.
class SkyRenderer {
public:
    SkyRenderer() = default;
    ~SkyRenderer() = default;

    bool init(GpuContext& gpu);
    void destroy(SDL_GPUDevice* device);

    void draw(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass, const GpuContext& gpu,
              const derivean::Frame& frame, const CameraMatrices& cam,
              const SkyUniforms& sky, float pixelScale, float elapsedSec);

    // Shared 8K Gaia DR2 Milky Way GPU texture (reused directly by GlobeRenderer to avoid duplicate VRAM; DREV-023).
    [[nodiscard]] SDL_GPUTexture* milkyWayTexture() const noexcept { return milkyWayTex_; }

private:
    SDL_GPUGraphicsPipeline* skyPipeline_{};
    SDL_GPUGraphicsPipeline* starPipeline_{};
    SDL_GPUGraphicsPipeline* auroraPipeline_{};
    SDL_GPUTexture* milkyWayTex_{};
    SDL_GPUTexture* moonTex_{};
    SDL_GPUBuffer* starBuffer_{};
    uint32_t starCount_{};
};

} // namespace derivean::render
