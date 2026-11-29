#pragma once

#include "camera/type/Camera.hpp"
#include "clouds/fn/CloudFieldState.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"
#include "weather/type/LightningState.hpp"

#include <array>

namespace derivean::render {

// Owns GPU pipelines and state for 3D fractal Lichtenberg lightning bolts
// and the depth-aware 3D volumetric Supercell Tornado & Rotating Wall Cloud raymarcher.
class StormFxPass {
public:
    bool init(GpuContext& gpu);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Advances active lightning bolts, builds render-space 3D segments, and computes cloud/fog/ground flash outputs.
    const LightningFrameOutput& step(const derivean::Frame& frame,
                                     const std::array<double, 3>& renderOrigin, float dt);

    // Draws 3D HDR branched plasma bolts directly into the main HDR+Depth pass (occluded by reversed-Z terrain).
    void drawLightning(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                       const CameraMatrices& cam, const SkyUniforms& sky) const;

    // Marches the 3D volumetric tornado funnel into half-res gpu.fogColor(); returns true if rendered.
    bool drawTornado(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                     const derivean::Frame& frame, const CameraMatrices& cam,
                     const SkyUniforms& sky, const CloudSkyGpu& cloudSky,
                     bool cloudsActive, float elapsedSec,
                     SDL_GPUTexture* bandsTex, SDL_GPUTexture* shapesTex,
                     SDL_GPUTexture* detailsTex, SDL_GPUTexture* levelsTex) const;

    // Marches the volcanic column and transported ash into half-res gpu.fogColor().
    bool drawVolcanoPlume(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                          const CameraMatrices& cam, const SkyUniforms& sky, const CloudSkyGpu& cloudSky,
                          bool cloudsActive, float elapsedSec, bool blendUnder,
                          SDL_GPUTexture* bandsTex, SDL_GPUTexture* shapesTex,
                          SDL_GPUTexture* detailsTex, SDL_GPUTexture* levelsTex,
                          SDL_GPUTexture* cloudColor) const;

    [[nodiscard]] const LightningFrameOutput& lightningOutput() const noexcept { return lastOut_; }

private:
    SDL_GPUGraphicsPipeline* lightningPipeline_{};
    SDL_GPUGraphicsPipeline* tornadoPipeline_{};
    SDL_GPUGraphicsPipeline* volcanoPipeline_{};
    SDL_GPUGraphicsPipeline* volcanoBlendPipeline_{};
    LightningFieldState state_{};
    LightningFrameOutput lastOut_{};
};

} // namespace derivean::render
