#pragma once

#include "cascade-shadows/schema/CascadeShadowFramePlan.hpp"
#include "cascade-shadows/schema/SurfaceDepthPassMode.hpp"
#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"

#include <SDL3/SDL_gpu.h>
#include <SDL3/SDL_rect.h>
#include <chrono>
#include <cstdint>
#include <optional>

namespace derivean::render {
namespace device {
class GraphicsDevice;
}

namespace world {

// RAII owner for the 2048x2048x3 D32_FLOAT directional cascade shadow map array, nearest depth sampler,
// and depth-only surface pipelines used by both 3-cascade shadows and the reversed-Z camera depth prepass.
class CascadeShadowRenderer {
  public:
    CascadeShadowRenderer() = default;
    ~CascadeShadowRenderer();
    CascadeShadowRenderer(const CascadeShadowRenderer&) = delete;
    CascadeShadowRenderer& operator=(const CascadeShadowRenderer&) = delete;

    [[nodiscard]] bool initialize(const device::GraphicsDevice& graphicsDevice);
    void release() noexcept;
    void finishSubmission(bool wasSubmitted) noexcept;

    // Records all 3 directional shadow cascades into the 2D array texture (or cleanly skips on dark nights).
    template <typename RecordGeometryCallback>
    [[nodiscard]] bool renderShadowCascades(SDL_GPUCommandBuffer* commandBuffer, const CascadeShadowFramePlan& plan,
                                            const PlanetSurfaceUniforms& baseSurfaceUniforms,
                                            RecordGeometryCallback&& recordGeometry) noexcept {
        if (device_ == nullptr || commandBuffer == nullptr || shadowDepthArrayTexture_ == nullptr) {
            return false;
        }
        const auto started = std::chrono::steady_clock::now();
        lastShadowCascadesActive_ = plan.shadowPassActive;
        if (!plan.shadowPassActive) {
            const bool cleared = clearUninitializedShadowLayersIfNeeded(commandBuffer);
            lastShadowPassEncodeMilliseconds_ =
                std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - started).count();
            return cleared;
        }

        for (std::uint32_t cascadeIndex = 0U; cascadeIndex < cascadeShadowLayerCount; ++cascadeIndex) {
            SDL_GPURenderPass* shadowRenderPass = beginShadowCascadePass(commandBuffer, cascadeIndex);
            if (shadowRenderPass == nullptr) {
                return false;
            }
            PlanetSurfaceUniforms cascadeUniforms = baseSurfaceUniforms;
            cascadeUniforms.viewProjection = plan.shaderUniforms.lightViewProjectionMatrices[cascadeIndex];
            cascadeUniforms.reservedOutputPaddingOne = 1.0f;
            recordGeometry(shadowRenderPass, commandBuffer, cascadeUniforms, SurfaceDepthPassMode::ShadowCascade);
            SDL_EndGPURenderPass(shadowRenderPass);
        }
        hasPendingShadowTextureInitialization_ = true;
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

    [[nodiscard]] SDL_GPUGraphicsPipeline* surfaceDepthPipeline(SurfaceDepthPassMode depthPassMode) const noexcept {
        return depthPassMode == SurfaceDepthPassMode::ShadowCascade ? shadowHeightfieldPipeline_
                                                                    : prepassHeightfieldPipeline_;
    }

    [[nodiscard]] double lastShadowPassEncodeMilliseconds() const noexcept {
        return lastShadowPassEncodeMilliseconds_;
    }

    [[nodiscard]] double lastDepthPrepassEncodeMilliseconds() const noexcept {
        return lastDepthPrepassEncodeMilliseconds_;
    }

    [[nodiscard]] bool lastShadowCascadesActive() const noexcept {
        return lastShadowCascadesActive_;
    }

  private:
    [[nodiscard]] SDL_GPURenderPass* beginShadowCascadePass(SDL_GPUCommandBuffer* commandBuffer,
                                                            std::uint32_t cascadeIndex) const noexcept;
    [[nodiscard]] SDL_GPURenderPass* beginCameraDepthPrepass(SDL_GPUCommandBuffer* commandBuffer,
                                                             SDL_GPUTexture* depthTarget,
                                                             const std::optional<SDL_Rect>& viewport) const noexcept;
    [[nodiscard]] bool clearUninitializedShadowLayersIfNeeded(SDL_GPUCommandBuffer* commandBuffer) noexcept;

    SDL_GPUDevice* device_ = nullptr;
    SDL_GPUTexture* shadowDepthArrayTexture_ = nullptr;
    SDL_GPUSampler* nearestClampSampler_ = nullptr;
    SDL_GPUGraphicsPipeline* shadowHeightfieldPipeline_ = nullptr;
    SDL_GPUGraphicsPipeline* prepassHeightfieldPipeline_ = nullptr;
    bool hasInitializedShadowTexture_ = false;
    bool hasPendingShadowTextureInitialization_ = false;
    bool lastShadowCascadesActive_ = false;
    double lastShadowPassEncodeMilliseconds_ = 0.0;
    double lastDepthPrepassEncodeMilliseconds_ = 0.0;
};

} // namespace world
} // namespace derivean::render
