#pragma once

#include "camera/type/Camera.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"

#include <cstdint>

namespace derivean::render {

// Owns half-res 3D volumetric cloud raymarching, heterogeneous wispy valley fog & rainbows, and rain/snow streaks.
class AtmospherePass {
public:
    bool init(GpuContext& gpu);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Uploads updated 2D cloud cover field when `@engine` delivers a new `CloudProjection`.
    void syncCloudField(SDL_GPUDevice* device, const derivean::Frame& frame);

    // Renders half-res volumetric clouds into `gpu.cloudColor()` and valley fog/rainbow into `gpu.fogColor()`.
    void drawHalfResAtmosphere(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                               const derivean::Frame& frame, const CameraMatrices& cam,
                               const SkyUniforms& sky, float elapsedSec);

    // Draws 3D rain & snow precipitation streaks directly into the main HDR+Depth pass.
    void drawPrecipitation(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                           const derivean::Frame& frame, const CameraMatrices& cam,
                           const SkyUniforms& sky, float elapsedSec);

private:
    SDL_GPUGraphicsPipeline* cloudPipeline_{};
    SDL_GPUGraphicsPipeline* fogPipeline_{};
    SDL_GPUGraphicsPipeline* precipPipeline_{};
    SDL_GPUTexture* cloudFieldTex_{};

    bool hasCloudField_{};
    float fieldOriginX_{};
    float fieldOriginZ_{};
    float fieldSpan_{64000.0f};
    uint32_t frameIdx_{};
};

} // namespace derivean::render
