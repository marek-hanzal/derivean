#include "cascade-shadows/service/CascadeShadowRenderer.hpp"

#include "cascade-shadows/constant/CascadeShadowSettings.hpp"
#include "cascade-shadows/fn/AcquireDepthOnlySurfacePipeline.hpp"
#include "device/service/GraphicsDevice.hpp"

namespace derivean::render::world {

CascadeShadowRenderer::~CascadeShadowRenderer() {
    release();
}

bool CascadeShadowRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    if (device_ != nullptr) {
        return true;
    }
    device_ = graphicsDevice.deviceHandle();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    if (device_ == nullptr || nearestClampSampler_ == nullptr) {
        release();
        return false;
    }

    const SDL_GPUTextureCreateInfo shadowArrayDescription{
        .type = SDL_GPU_TEXTURETYPE_2D_ARRAY,
        .format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT,
        .usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET | SDL_GPU_TEXTUREUSAGE_SAMPLER,
        .width = cascadeShadowMapResolution,
        .height = cascadeShadowMapResolution,
        .layer_count_or_depth = cascadeShadowLayerCount,
        .num_levels = 1U,
        .sample_count = SDL_GPU_SAMPLECOUNT_1,
        .props = 0U,
    };
    shadowDepthArrayTexture_ = SDL_CreateGPUTexture(device_, &shadowArrayDescription);

    const device::ShaderLoadSpecification surfaceVertexSpecification{
        .resourcePath = "shader/planet-surface/PlanetSurface.vert",
        .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
        .storageBufferCount = 1U,
        .uniformBufferCount = 1U,
    };
    shadowHeightfieldPipeline_ = acquireDepthOnlySurfacePipeline(
        graphicsDevice, "planet-surface-heightfield", surfaceVertexSpecification, SurfaceDepthPassMode::ShadowCascade,
        SDL_GPU_CULLMODE_BACK, "shader/planet-surface/SurfaceShadowDepth.frag");
    prepassHeightfieldPipeline_ =
        acquireDepthOnlySurfacePipeline(graphicsDevice, "planet-surface-heightfield", surfaceVertexSpecification,
                                        SurfaceDepthPassMode::CameraDepthPrepass);

    hasInitializedShadowTexture_ = false;
    hasPendingShadowTextureInitialization_ = false;
    if (shadowDepthArrayTexture_ == nullptr || nearestClampSampler_ == nullptr ||
        shadowHeightfieldPipeline_ == nullptr || prepassHeightfieldPipeline_ == nullptr) {
        release();
        return false;
    }
    return true;
}

void CascadeShadowRenderer::release() noexcept {
    if (device_ != nullptr && shadowDepthArrayTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(device_, shadowDepthArrayTexture_);
    }
    device_ = nullptr;
    shadowDepthArrayTexture_ = nullptr;
    nearestClampSampler_ = nullptr;
    shadowHeightfieldPipeline_ = nullptr;
    prepassHeightfieldPipeline_ = nullptr;
    hasInitializedShadowTexture_ = false;
    hasPendingShadowTextureInitialization_ = false;
    lastShadowCascadesActive_ = false;
    lastShadowPassEncodeMilliseconds_ = 0.0;
    lastDepthPrepassEncodeMilliseconds_ = 0.0;
}

void CascadeShadowRenderer::finishSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted && hasPendingShadowTextureInitialization_) {
        hasInitializedShadowTexture_ = true;
    }
    hasPendingShadowTextureInitialization_ = false;
}

SDL_GPURenderPass* CascadeShadowRenderer::beginShadowCascadePass(SDL_GPUCommandBuffer* commandBuffer,
                                                                 std::uint32_t cascadeIndex) const noexcept {
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = shadowDepthArrayTexture_,
        .clear_depth = 1.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
        .stencil_load_op = SDL_GPU_LOADOP_DONT_CARE,
        .stencil_store_op = SDL_GPU_STOREOP_DONT_CARE,
        .cycle = false,
        .clear_stencil = 0U,
        .mip_level = 0U,
        .layer = static_cast<Uint8>(cascadeIndex),
    };
    return SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &depthTargetInformation);
}

SDL_GPURenderPass* CascadeShadowRenderer::beginCameraDepthPrepass(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* depthTarget,
    const std::optional<SDL_Rect>& viewport) const noexcept {
    const SDL_GPUDepthStencilTargetInfo depthTargetInformation{
        .texture = depthTarget,
        .clear_depth = 0.0f,
        .load_op = SDL_GPU_LOADOP_CLEAR,
        .store_op = SDL_GPU_STOREOP_STORE,
        .stencil_load_op = SDL_GPU_LOADOP_DONT_CARE,
        .stencil_store_op = SDL_GPU_STOREOP_DONT_CARE,
        .cycle = false,
        .clear_stencil = 0U,
        .mip_level = 0U,
        .layer = 0U,
    };
    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, nullptr, 0U, &depthTargetInformation);
    if (renderPass == nullptr) {
        return nullptr;
    }
    if (viewport && viewport->w > 0 && viewport->h > 0) {
        const SDL_Rect& viewportRectangle = *viewport;
        const SDL_GPUViewport gpuViewport{
            static_cast<float>(viewportRectangle.x),
            static_cast<float>(viewportRectangle.y),
            static_cast<float>(viewportRectangle.w),
            static_cast<float>(viewportRectangle.h),
            0.0f,
            1.0f,
        };
        SDL_SetGPUViewport(renderPass, &gpuViewport);
        SDL_SetGPUScissor(renderPass, &viewportRectangle);
    }
    return renderPass;
}

bool CascadeShadowRenderer::clearUninitializedShadowLayersIfNeeded(SDL_GPUCommandBuffer* commandBuffer) noexcept {
    if (hasInitializedShadowTexture_) {
        return true;
    }
    for (std::uint32_t cascadeIndex = 0U; cascadeIndex < cascadeShadowLayerCount; ++cascadeIndex) {
        SDL_GPURenderPass* clearPass = beginShadowCascadePass(commandBuffer, cascadeIndex);
        if (clearPass == nullptr) {
            return false;
        }
        SDL_EndGPURenderPass(clearPass);
    }
    hasPendingShadowTextureInitialization_ = true;
    return true;
}

void CascadeShadowRenderer::bindShadowMap(SDL_GPURenderPass* renderPass, std::uint32_t slotIndex) const noexcept {
    if (renderPass == nullptr || shadowDepthArrayTexture_ == nullptr || nearestClampSampler_ == nullptr) {
        return;
    }
    const SDL_GPUTextureSamplerBinding shadowBinding{shadowDepthArrayTexture_, nearestClampSampler_};
    SDL_BindGPUFragmentSamplers(renderPass, slotIndex, &shadowBinding, 1U);
}

} // namespace derivean::render::world
