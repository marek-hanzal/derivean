#include "reference-grid/service/CatalogReferenceGridRenderer.hpp"

#include "resource/fn/CatalogEmbeddedPipelines.hpp"

namespace derivean::catalog {

CatalogReferenceGridRenderer::~CatalogReferenceGridRenderer() {
    shutdown();
}

bool CatalogReferenceGridRenderer::initialize(const render::device::GraphicsDevice& graphicsDevice,
                                              std::string& errorMessageOut) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        errorMessageOut = "GraphicsDevice handle is null for reference grid renderer.";
        return false;
    }

    SDL_GPUColorTargetDescription colorTargetDescription{};
    colorTargetDescription.format = graphicsDevice.swapchainFormat();
    colorTargetDescription.blend_state.enable_blend = true;
    colorTargetDescription.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorTargetDescription.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    colorTargetDescription.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
    colorTargetDescription.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
    colorTargetDescription.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
    colorTargetDescription.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

    SDL_GPUGraphicsPipelineCreateInfo pipelineCreateDescription{};
    pipelineCreateDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
    pipelineCreateDescription.depth_stencil_state.enable_depth_test = false;
    pipelineCreateDescription.depth_stencil_state.enable_depth_write = false;
    pipelineCreateDescription.target_info.color_target_descriptions = &colorTargetDescription;
    pipelineCreateDescription.target_info.num_color_targets = 1U;
    pipelineCreateDescription.target_info.has_depth_stencil_target = false;

    overlayPipeline_ = createCatalogEmbeddedGraphicsPipeline(
        gpuDevice_, "shader/CatalogTurntable.vert", "shader/CatalogReferenceGrid.frag",
        CatalogEmbeddedGraphicsShaderBindings{
            .vertexSamplerCount = 0U,
            .vertexStorageBufferCount = 0U,
            .vertexUniformBufferCount = 0U,
            .fragmentSamplerCount = 0U,
            .fragmentStorageBufferCount = 0U,
            .fragmentUniformBufferCount = 1U,
        },
        pipelineCreateDescription, "ReferenceGrid", errorMessageOut);
    if (overlayPipeline_ == nullptr) {
        shutdown();
        return false;
    }
    return true;
}

void CatalogReferenceGridRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    if (overlayPipeline_ != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, overlayPipeline_);
        overlayPipeline_ = nullptr;
    }
    gpuDevice_ = nullptr;
}

bool CatalogReferenceGridRenderer::recordOverlay(SDL_GPUCommandBuffer* commandBuffer,
                                                 SDL_GPUTexture* colorTargetTexture,
                                                 const CatalogReferenceGridUniforms& referenceGridUniforms,
                                                 SDL_Rect viewportRectangle) const {
    if (gpuDevice_ == nullptr || overlayPipeline_ == nullptr || commandBuffer == nullptr ||
        colorTargetTexture == nullptr || viewportRectangle.w <= 0 || viewportRectangle.h <= 0) {
        return false;
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.load_op = SDL_GPU_LOADOP_LOAD;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
    if (renderPass == nullptr) {
        return false;
    }
    const SDL_GPUViewport viewport{
        static_cast<float>(viewportRectangle.x),
        static_cast<float>(viewportRectangle.y),
        static_cast<float>(viewportRectangle.w),
        static_cast<float>(viewportRectangle.h),
        0.0f,
        1.0f,
    };
    SDL_SetGPUViewport(renderPass, &viewport);
    SDL_SetGPUScissor(renderPass, &viewportRectangle);
    SDL_BindGPUGraphicsPipeline(renderPass, overlayPipeline_);
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &referenceGridUniforms, sizeof(referenceGridUniforms));
    SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::catalog
