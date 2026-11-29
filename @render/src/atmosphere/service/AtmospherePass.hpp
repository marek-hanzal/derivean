#pragma once

#include "camera/type/Camera.hpp"
#include "clouds/fn/CloudFieldState.hpp"
#include "clouds/fn/NoiseVolumes.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/type/GpuUniforms.hpp"
#include "weather/service/StormFxPass.hpp"

#include <array>
#include <cmath>
#include <cstdint>
#include <optional>
#include <vector>

namespace derivean::render {

// Lightweight CPU copy of the active 32x32 cloud field for rainbow sun-pierce, rain-curtain distance,
// and vertical precipitation ceiling queries (DREV-021, DREV-027).
struct CloudFieldCache {
    int size{};
    double cell{12000.0};
    double originX{}, originZ{};
    std::vector<float> b0Cover, b0Base, b0Depth;
    std::vector<float> b1Cover, b1Depth;
    std::vector<float> b2Cover, b2Depth;
    std::vector<float> rain;
};

// Owns 1:1 3D volumetric cloud raymarching, temporal reprojection, 2-cascade ground cloud shadow maps,
// shared half-res linear depth extraction, wispy valley fog & rainbows, and 3D precipitation streaks.
class AtmospherePass {
public:
    bool init(GpuContext& gpu);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Syncs weather band snapshots and updates 2-cascade 512^2 R8_UNORM ground cloud shadows before main pass.
    void updateCloudShadows(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                            const derivean::Frame& frame, const CameraMatrices& cam,
                            const SkyUniforms& sky, float elapsedSec,
                            ShadowFragUniforms& ioShadow);

    // Extracts half-res linear depth, marches 3D volumetric clouds + temporal resolve, optional 3D tornado, and valley fog/rainbow.
    void drawHalfResAtmosphere(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                               const derivean::Frame& frame, const CameraMatrices& cam,
                               const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
                               const StormFxPass& stormFx, float elapsedSec);

    // Draws 3D rain & snow precipitation streaks directly into the main HDR+Depth pass.
    void drawPrecipitation(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                           const derivean::Frame& frame, const CameraMatrices& cam,
                           const SkyUniforms& sky, float elapsedSec);

    [[nodiscard]] SDL_GPUTexture* resolvedCloudsTexture(const GpuContext& gpu) const noexcept {
        return gpu.cloudHistory(historyIdx_);
    }
    [[nodiscard]] SDL_GPUTexture* snowTexture() const noexcept { return field_.snowTexture(); }
    [[nodiscard]] bool cloudsActive() const noexcept { return cloudsActive_; }
    [[nodiscard]] float overheadSunTrans() const noexcept {
        if (!cloudsActive_) return 1.0f;
        return 1.0f - overhead_.cover * (1.0f - std::exp(-overhead_.opticalDepth * 0.65f));
    }

private:
    struct ShadowCascadeState {
        float span{};
        double refreshMs{};
        double lastMs{-1e9};
        glm::vec3 centre{0.0f};
        glm::vec3 lastSun{0.0f, 1.0f, 0.0f};
    };

    CloudNoiseVolumes noise_{};
    CloudFieldState field_{};
    CloudSkyGpu currentSky_{};
    CloudOverhead overhead_{};

    SDL_GPUGraphicsPipeline* halfDepthPipeline_{};
    SDL_GPUGraphicsPipeline* gtaoPipeline_{};
    SDL_GPUGraphicsPipeline* gtaoBlurPipeline_{};
    SDL_GPUGraphicsPipeline* cloudPipeline_{};
    SDL_GPUGraphicsPipeline* cloudResolvePipeline_{};
    SDL_GPUGraphicsPipeline* cloudShadowPipeline_{};
    SDL_GPUGraphicsPipeline* fogPipeline_{};
    SDL_GPUGraphicsPipeline* fogBlendPipeline_{};
    SDL_GPUGraphicsPipeline* precipPipeline_{};

    std::array<ShadowCascadeState, CloudShadowCascadeCount> shadowCascades_{};
    CloudFieldCache cache_{};
    glm::mat4 pastClip_{1.0f};
    std::array<double, 3> lastEyeWorld_{0.0, 0.0, 0.0};
    uint32_t lastFullW_{0};
    uint32_t lastFullH_{0};
    uint32_t lastHalfW_{0};
    uint32_t lastHalfH_{0};
    int historyIdx_{0};
    uint32_t cloudFrames_{0};
    uint32_t frameIdx_{0};
    bool cloudsActive_{false};
};

} // namespace derivean::render
