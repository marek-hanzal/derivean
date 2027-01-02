#pragma once

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/schema/CascadeShadowFramePlan.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <array>
#include <chrono>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec2.hpp>
#include <glm/vec3.hpp>
#include <glm/vec4.hpp>
#include <optional>
#include <type_traits>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// RAII owner for the 2048x2048x4 D32_FLOAT directional cascade shadow map array, nearest depth sampler,
// per-cascade snapped-texel dirty tracking / far-cascade throttling, and reversed-Z camera depth prepass.
class CascadeShadowRenderer {
  public:
    CascadeShadowRenderer() = default;
    ~CascadeShadowRenderer();
    CascadeShadowRenderer(const CascadeShadowRenderer&) = delete;
    CascadeShadowRenderer& operator=(const CascadeShadowRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    // Records dirty directional shadow cascades into the 2D array texture (throttling clean stationary cascades while
    // updating immediately on any sun/moon jump, chart rebase, FOV change, or snapped-texel boundary crossing).
    template <typename RecordGeometryCallback>
    [[nodiscard]] bool renderShadowCascades(SDL_GPUCommandBuffer* commandBuffer, const CascadeShadowFramePlan& plan,
                                            const PlanetSurfaceUniforms& baseSurfaceUniforms,
                                            RecordGeometryCallback&& recordGeometry) noexcept {
        if (device_ == nullptr || commandBuffer == nullptr || shadowDepthArrayTexture_ == nullptr) {
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        lastShadowCascadesActive_ = plan.shadowPassActive;
        pendingRenderedCascadeMask_ = 0U;
        if (!plan.shadowPassActive) {
            invalidateCachedCascadeStates();
            const bool cleared = clearUninitializedShadowLayersIfNeeded(commandBuffer);
            lastShadowPassEncodeMilliseconds_ =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            return cleared;
        }

        constexpr std::array<std::uint32_t, cascadeShadowLayerCount> stationaryRefreshIntervals{{1U, 2U, 3U, 4U}};
        for (std::uint32_t cascadeIndex = 0U; cascadeIndex < cascadeShadowLayerCount; ++cascadeIndex) {
            CachedCascadeLayerState& cached = cachedCascadeStates_[cascadeIndex];
            const bool dirty = shouldRenderCascadeLayer(cascadeIndex, plan, baseSurfaceUniforms, cached,
                                                        stationaryRefreshIntervals[cascadeIndex]);
            if (!dirty) {
                ++cached.framesSinceLastRender;
                continue;
            }
            SDL_GPURenderPass* shadowRenderPass = beginShadowCascadePass(commandBuffer, cascadeIndex);
            if (shadowRenderPass == nullptr) {
                return false;
            }
            PlanetSurfaceUniforms cascadeUniforms = baseSurfaceUniforms;
            cascadeUniforms.viewProjection = plan.shaderUniforms.lightViewProjectionMatrices[cascadeIndex];
            cascadeUniforms.isShadowDepthPass = 1.0f;
            if constexpr (std::is_invocable_v<RecordGeometryCallback, SDL_GPURenderPass*, SDL_GPUCommandBuffer*,
                                              const PlanetSurfaceUniforms&, SurfaceDepthPassMode, std::uint32_t>) {
                recordGeometry(shadowRenderPass, commandBuffer, cascadeUniforms, SurfaceDepthPassMode::ShadowCascade,
                               cascadeIndex);
            } else {
                recordGeometry(shadowRenderPass, commandBuffer, cascadeUniforms, SurfaceDepthPassMode::ShadowCascade);
            }
            SDL_EndGPURenderPass(shadowRenderPass);

            cached = CachedCascadeLayerState{
                .lightDirectionUnit = plan.activeLightDirectionUnit,
                .snappedLightCenterMeters = plan.snappedLightCentersMeters[cascadeIndex],
                .snappedLightDepthCenterMeters = plan.snappedLightDepthCentersMeters[cascadeIndex],
                .boundingRadiusMeters = plan.boundingSphereRadiiMeters[cascadeIndex],
                .chartUpWorld = baseSurfaceUniforms.chartUpWorldAndReserved,
                .lightSelector = plan.shaderUniforms.activeAndBlendParameters.y,
                .framesSinceLastRender = 1U,
                .valid = true,
            };
            pendingRenderedCascadeMask_ =
                static_cast<std::uint8_t>(pendingRenderedCascadeMask_ | static_cast<std::uint8_t>(1U << cascadeIndex));
        }
        if (pendingRenderedCascadeMask_ == 0x0FU) {
            hasPendingShadowTextureInitialization_ = true;
        }
        if (warmupFramesCompleted_ < 4U) {
            ++warmupFramesCompleted_;
        }
        lastShadowPassEncodeMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        return true;
    }

    // Records the reversed-Z camera depth prepass into depthTarget (CLEAR = 0.0, STORE) before Compute GTAO & Pass 1.
    template <typename RecordGeometryCallback>
    [[nodiscard]] bool recordDepthPrepass(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* depthTarget,
                                          const std::optional<SDL_Rect>& viewport,
                                          const PlanetSurfaceUniforms& surfaceUniforms,
                                          RecordGeometryCallback&& recordGeometry) noexcept {
        if (device_ == nullptr || commandBuffer == nullptr || depthTarget == nullptr) {
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        SDL_GPURenderPass* depthPrepass = beginCameraDepthPrepass(commandBuffer, depthTarget, viewport);
        if (depthPrepass == nullptr) {
            return false;
        }
        recordGeometry(depthPrepass, commandBuffer, surfaceUniforms, SurfaceDepthPassMode::CameraDepthPrepass);
        SDL_EndGPURenderPass(depthPrepass);
        lastDepthPrepassEncodeMilliseconds_ =
            std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
        return true;
    }

    void bindShadowMap(SDL_GPURenderPass* renderPass, std::uint32_t slotIndex = 12U) const noexcept;

    [[nodiscard]] double lastShadowPassEncodeMilliseconds() const noexcept {
        return lastShadowPassEncodeMilliseconds_;
    }

    [[nodiscard]] double lastDepthPrepassEncodeMilliseconds() const noexcept {
        return lastDepthPrepassEncodeMilliseconds_;
    }

    [[nodiscard]] bool lastShadowCascadesActive() const noexcept {
        return lastShadowCascadesActive_;
    }

    [[nodiscard]] std::size_t allocatedGpuBytes() const noexcept {
        return shadowDepthArrayTexture_ != nullptr ? static_cast<std::size_t>(cascadeShadowMapResolution) *
                                                         static_cast<std::size_t>(cascadeShadowMapResolution) *
                                                         static_cast<std::size_t>(cascadeShadowLayerCount) * 4ULL
                                                   : 0U;
    }

  private:
    struct CachedCascadeLayerState {
        glm::dvec3 lightDirectionUnit{0.0, 1.0, 0.0};
        glm::dvec2 snappedLightCenterMeters{0.0, 0.0};
        double snappedLightDepthCenterMeters = 0.0;
        double boundingRadiusMeters = 0.0;
        glm::vec4 chartUpWorld{0.0f, 1.0f, 0.0f, 0.0f};
        float lightSelector = 0.0f;
        std::uint32_t framesSinceLastRender = 0U;
        bool valid = false;
    };

    [[nodiscard]] bool shouldRenderCascadeLayer(std::uint32_t cascadeIndex, const CascadeShadowFramePlan& plan,
                                                const PlanetSurfaceUniforms& baseSurfaceUniforms,
                                                const CachedCascadeLayerState& cached,
                                                std::uint32_t maximumStationaryInterval) const noexcept {
        static_cast<void>(cascadeIndex);
        if (!hasInitializedShadowTexture_ || warmupFramesCompleted_ < 4U || !cached.valid ||
            cached.framesSinceLastRender >= maximumStationaryInterval ||
            cached.lightSelector != plan.shaderUniforms.activeAndBlendParameters.y) {
            return true;
        }
        if (glm::dot(plan.activeLightDirectionUnit, cached.lightDirectionUnit) < 0.999998) {
            return true;
        }
        const glm::vec3 chartDelta =
            glm::vec3(baseSurfaceUniforms.chartUpWorldAndReserved) - glm::vec3(cached.chartUpWorld);
        if (glm::dot(chartDelta, chartDelta) > 1.0e-10f) {
            return true;
        }
        if (std::abs(plan.boundingSphereRadiiMeters[cascadeIndex] - cached.boundingRadiusMeters) > 1.0e-4) {
            return true;
        }
        const double toleranceMeters = 1.0e-4;
        if (std::abs(plan.snappedLightCentersMeters[cascadeIndex].x - cached.snappedLightCenterMeters.x) >
                toleranceMeters ||
            std::abs(plan.snappedLightCentersMeters[cascadeIndex].y - cached.snappedLightCenterMeters.y) >
                toleranceMeters ||
            std::abs(plan.snappedLightDepthCentersMeters[cascadeIndex] - cached.snappedLightDepthCenterMeters) >
                toleranceMeters) {
            return true;
        }
        return false;
    }

    void invalidateCachedCascadeStates() noexcept {
        warmupFramesCompleted_ = 0U;
        for (CachedCascadeLayerState& state : cachedCascadeStates_) {
            state.valid = false;
        }
    }

    [[nodiscard]] SDL_GPURenderPass* beginShadowCascadePass(SDL_GPUCommandBuffer* commandBuffer,
                                                            std::uint32_t cascadeIndex) const noexcept;
    [[nodiscard]] SDL_GPURenderPass* beginCameraDepthPrepass(SDL_GPUCommandBuffer* commandBuffer,
                                                             SDL_GPUTexture* depthTarget,
                                                             const std::optional<SDL_Rect>& viewport) const noexcept;
    [[nodiscard]] bool clearUninitializedShadowLayersIfNeeded(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTexture* shadowDepthArrayTexture_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    std::array<CachedCascadeLayerState, cascadeShadowLayerCount> cachedCascadeStates_{};
    std::uint8_t pendingRenderedCascadeMask_ = 0U;
    std::uint32_t warmupFramesCompleted_ = 0U;
    bool hasInitializedShadowTexture_ = false;
    bool hasPendingShadowTextureInitialization_ = false;
    bool lastShadowCascadesActive_ = false;
    double lastShadowPassEncodeMilliseconds_ = 0.0;
    double lastDepthPrepassEncodeMilliseconds_ = 0.0;
};

} // namespace world
} // namespace derivean::render
