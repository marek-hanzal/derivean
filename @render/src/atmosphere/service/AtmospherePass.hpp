#pragma once

#include "camera/type/Camera.hpp"
#include "clouds/fn/CloudFieldState.hpp"
#include "clouds/fn/NoiseVolumes.hpp"
#include "game/type/Frame.hpp"
#include "gpu/type/GpuContext.hpp"
#include "sky/fn/SkyLight.hpp"
#include "sky/type/GpuUniforms.hpp"
#include "weather/service/StormFxPass.hpp"
#include "weather/service/VolcanicFlowPass.hpp"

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
    // Lazily bakes the 3D cloud Worley/Perlin noise volumes on the first non-globe world frame.
    bool ensureNoiseVolumes(SDL_GPUDevice* device);
    void reset();
    void destroy(SDL_GPUDevice* device);

    // Uploads blended cloud/snow textures into the frame's single pre-pass copy pass (zero mid-frame command buffers).
    void syncCloudField(SDL_GPUDevice* device, SDL_GPUCopyPass* copy,
                        const derivean::Frame& frame, const CameraMatrices& cam,
                        float elapsedSec);

    // Updates 2-cascade 512^2 R8_UNORM ground cloud shadows & smooth weather presentation state before main pass.
    void updateCloudShadows(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                            const derivean::Frame& frame, const CameraMatrices& cam,
                            const SkyUniforms& sky, float elapsedSec,
                            ShadowFragUniforms& ioShadow);

    // Extracts opaque half-res linear depth and computes GTAO + 1-bounce SSGI before water/precipitation (no snow SSGI flashes).
    void drawOpaqueAo(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                      const CameraMatrices& cam, const SkyUniforms& sky);

    // Refreshes half-res linear depth (when water drew), marches 3D volumetric clouds + temporal resolve, optional 3D tornado, and valley fog/rainbow.
    void drawHalfResAtmosphere(SDL_GPUCommandBuffer* cmd, const GpuContext& gpu,
                               const derivean::Frame& frame, const CameraMatrices& cam,
                               const SkyUniforms& sky, const ShadowFragUniforms& shadowUniforms,
                               const StormFxPass& stormFx, const VolcanicFlowPass& flows,
                               float elapsedSec, bool refreshDepthHalf = true);

    // Draws 3D rain & snow precipitation streaks directly into the main HDR+Depth pass.
    void drawPrecipitation(SDL_GPUCommandBuffer* cmd, SDL_GPURenderPass* pass,
                           const derivean::Frame& frame, const CameraMatrices& cam,
                           const SkyUniforms& sky, float elapsedSec, float eyeDepth);

    [[nodiscard]] SDL_GPUTexture* resolvedCloudsTexture(const GpuContext& gpu) const noexcept {
        return gpu.cloudHistory(historyIdx_);
    }
    [[nodiscard]] SDL_GPUTexture* snowTexture() const noexcept { return field_.snowTexture(); }
    [[nodiscard]] bool cloudsActive() const noexcept { return cloudsActive_; }
    [[nodiscard]] float overheadSunTrans() const noexcept {
        if (!cloudsActive_) return 1.0f;
        return 1.0f - overhead_.cover * (1.0f - std::exp(-overhead_.opticalDepth * 0.65f));
    }

    // Evaluates physical 22-deg ice-halo & parhelia optical weights from cached Band 2 cirrus + diamond dust.
    [[nodiscard]] IceOpticsState iceOpticsFor(const derivean::Frame& frame, const SkyUniforms& sky) const;

private:
    struct ShadowCascadeState {
        float span{};
        double refreshMs{};
        double lastMs{-1e9};
        glm::vec3 centre{0.0f};
        glm::vec3 lastSun{0.0f, 1.0f, 0.0f};
        double cloudDriftAccum{0.0};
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
    glm::vec3 lastResolveSun_{0.0f, 1.0f, 0.0f};
    bool hasResolveSun_{false};
    glm::dvec2 fogDrift_{0.0, 0.0};
    glm::dvec2 rainDriftXZ_{0.0, 0.0};
    glm::dvec2 snowDriftXZ_{0.0, 0.0};
    bool hasFogCal_{false};
    double lastFogCalSec_{0.0};
    double lastAtmoWallSec_{-1.0};
    bool hasSmoothWx_{false};
    float smoothFogDensity_{0.0f};
    float smoothFogHeight_{55.0f};
    float smoothRainRate_{0.0f};
    float smoothSnowRate_{0.0f};
    float smoothWindX_{0.0f};
    float smoothWindZ_{0.0f};
    uint32_t lastFullW_{0};
    uint32_t lastFullH_{0};
    uint32_t lastHalfW_{0};
    uint32_t lastHalfH_{0};
    int historyIdx_{0};
    uint32_t cloudFrames_{0};
    uint32_t frameIdx_{0};
    bool cloudsActive_{false};
    bool noiseVolumesAttempted_{false};
};

} // namespace derivean::render
