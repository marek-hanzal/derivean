#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include "device/fn/GpuCommandCounters.hpp"
#include "device/fn/SwapchainColorSpaceNegotiation.hpp"
#include "interface-backend/fn/BuildInterfaceOverlayPipeline.hpp"

#include <RmlUi/Core/Matrix4.h>
#include <algorithm>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/vec4.hpp>

namespace derivean::render::interfaceBackend {

namespace {

struct InterfaceVertexUniforms {
    glm::mat4 projectionMatrix{1.0f};
    glm::vec4 translationAndFlags{0.0f};
};

struct InterfaceFragmentUniforms {
    glm::vec4 flags{0.0f};
};

[[nodiscard]] bool sameScissor(const SDL_Rect& left, const SDL_Rect& right) noexcept {
    return left.x == right.x && left.y == right.y && left.w == right.w && left.h == right.h;
}

} // namespace

void InterfaceRenderBackend::beginFrameRecording(std::uint32_t viewportWidthPixels,
                                                 std::uint32_t viewportHeightPixels) {
    viewportWidthPixels_ = std::max<std::uint32_t>(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max<std::uint32_t>(viewportHeightPixels, 1U);
    projectionMatrix_ = glm::ortho(0.0f, static_cast<float>(viewportWidthPixels_),
                                   static_cast<float>(viewportHeightPixels_), 0.0f, -1.0f, 1.0f);
    elementTransform_ = glm::mat4{1.0f};
    activeProjectionMatrix_ = projectionMatrix_;
    hasCustomTransform_ = false;
    hasAffineTransform_ = true;
    scissorEnabled_ = false;
    activeScissorRectangle_ =
        SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)};
    recordedDrawCommands_.clear();
    batchedVertices_.clear();
    batchedIndices_.clear();
    batchedDrawCommands_.clear();
}

void InterfaceRenderBackend::EnableScissorRegion(bool enableScissor) {
    scissorEnabled_ = enableScissor;
}

void InterfaceRenderBackend::SetScissorRegion(Rml::Rectanglei regionPixels) {
    const int clampedLeft = std::clamp(regionPixels.Left(), 0, static_cast<int>(viewportWidthPixels_));
    const int clampedTop = std::clamp(regionPixels.Top(), 0, static_cast<int>(viewportHeightPixels_));
    const int clampedRight = std::clamp(regionPixels.Right(), clampedLeft, static_cast<int>(viewportWidthPixels_));
    const int clampedBottom = std::clamp(regionPixels.Bottom(), clampedTop, static_cast<int>(viewportHeightPixels_));
    activeScissorRectangle_ = SDL_Rect{clampedLeft, clampedTop, clampedRight - clampedLeft, clampedBottom - clampedTop};
}

void InterfaceRenderBackend::SetTransform(const Rml::Matrix4f* transform) {
    elementTransform_ = glm::mat4{1.0f};
    activeProjectionMatrix_ = projectionMatrix_;
    hasCustomTransform_ = false;
    hasAffineTransform_ = true;
    if (transform == nullptr) {
        return;
    }

    for (int columnIndex = 0; columnIndex < 4; ++columnIndex) {
        const auto column = transform->GetColumn(columnIndex);
        elementTransform_[columnIndex] = {column.x, column.y, column.z, column.w};
    }
    hasCustomTransform_ = true;
    hasAffineTransform_ = elementTransform_[0][3] == 0.0f && elementTransform_[1][3] == 0.0f &&
                          elementTransform_[2][3] == 0.0f && elementTransform_[3][3] == 1.0f;
    // Rml transforms window coordinates after applying its layout translation.
    activeProjectionMatrix_ *= elementTransform_;
}

bool InterfaceRenderBackend::uploadAndDrawFrame(
    SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture, SDL_GPUTextureFormat targetFormatOverride,
    const std::optional<device::SwapchainColorSpaceConfiguration>& displayOutputOverride) {
    if (gpuDevice_ == nullptr || graphicsDevice_ == nullptr || commandBuffer == nullptr ||
        colorTargetTexture == nullptr || geometryCompilationFailed_ || textureGenerationFailed_) {
        return false;
    }

    const SDL_GPUTextureFormat effectiveFormat = (targetFormatOverride != SDL_GPU_TEXTUREFORMAT_INVALID)
                                                     ? targetFormatOverride
                                                     : graphicsDevice_->swapchainFormat();
    if (interfacePipeline_ == nullptr || cachedInterfacePipelineFormat_ != effectiveFormat) {
        SDL_GPUGraphicsPipeline* acquiredPipeline = acquireInterfaceOverlayPipeline(*graphicsDevice_, effectiveFormat);
        if (acquiredPipeline == nullptr) {
            return false;
        }
        interfacePipeline_ = acquiredPipeline;
        cachedInterfacePipelineFormat_ = effectiveFormat;
    }

    device::SwapchainColorSpaceConfiguration activeDisplayOutput{};
    if (displayOutputOverride.has_value()) {
        activeDisplayOutput = *displayOutputOverride;
    } else if (effectiveFormat == graphicsDevice_->swapchainFormat() &&
               graphicsDevice_->activeHdrOutputMode() != device::DisplayOutputMode::StandardDynamicRange) {
        activeDisplayOutput = graphicsDevice_->swapchainColorSpaceConfiguration();
    }
    const float displayOutputModeValue = static_cast<float>(activeDisplayOutput.activeOutputMode);
    const float sdrPaperWhiteNitsValue = std::clamp(activeDisplayOutput.sdrPaperWhiteNits,
                                                    device::minimumSdrPaperWhiteNits, device::maximumSdrPaperWhiteNits);
    constexpr float edrPaperWhiteScaleValue = 1.0f;

    bool batchedUploadSucceeded = false;
    uploadBatchRecorded_ = recordFrameUploads(commandBuffer, batchedUploadSucceeded);

    if (!recordedDrawCommands_.empty() && interfacePipeline_ != nullptr) {
        SDL_GPUColorTargetInfo colorTarget{};
        colorTarget.texture = colorTargetTexture;
        colorTarget.load_op = SDL_GPU_LOADOP_LOAD;
        colorTarget.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
        if (renderPass == nullptr) {
            return false;
        }
        SDL_BindGPUGraphicsPipeline(renderPass, interfacePipeline_);

        if (batchedUploadSucceeded && !batchedDrawCommands_.empty() && batchedVertexBuffer_ != nullptr &&
            batchedIndexBuffer_ != nullptr) {
            const SDL_GPUBufferBinding vertexBinding{batchedVertexBuffer_, 0U};
            SDL_BindGPUVertexBuffers(renderPass, 0U, &vertexBinding, 1U);
            const SDL_GPUBufferBinding indexBinding{batchedIndexBuffer_, 0U};
            SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);

            bool hasBoundState = false;
            SDL_Rect lastScissor{};
            SDL_GPUTexture* lastTexture = nullptr;
            float lastHasTextureFlag = -1.0f;
            glm::mat4 lastProjection{0.0f};
            float lastTranslationX = 0.0f;
            float lastTranslationY = 0.0f;

            for (const BatchedDrawCommand& batch : batchedDrawCommands_) {
                if (!hasBoundState || !sameScissor(lastScissor, batch.scissorRectangle)) {
                    SDL_SetGPUScissor(renderPass, &batch.scissorRectangle);
                    lastScissor = batch.scissorRectangle;
                }
                if (!hasBoundState || lastProjection != batch.projectionMatrix ||
                    lastTranslationX != batch.translationX || lastTranslationY != batch.translationY ||
                    lastHasTextureFlag != batch.hasTextureFlag) {
                    const InterfaceVertexUniforms vertexUniforms{
                        .projectionMatrix = batch.projectionMatrix,
                        .translationAndFlags =
                            glm::vec4{batch.translationX, batch.translationY, batch.hasTextureFlag, 0.0f},
                    };
                    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &vertexUniforms, sizeof(vertexUniforms));
                    lastProjection = batch.projectionMatrix;
                    lastTranslationX = batch.translationX;
                    lastTranslationY = batch.translationY;
                }
                if (!hasBoundState || lastHasTextureFlag != batch.hasTextureFlag) {
                    const InterfaceFragmentUniforms fragmentUniforms{
                        .flags = glm::vec4{batch.hasTextureFlag, displayOutputModeValue, sdrPaperWhiteNitsValue,
                                           edrPaperWhiteScaleValue},
                    };
                    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));
                    lastHasTextureFlag = batch.hasTextureFlag;
                }
                if (!hasBoundState || lastTexture != batch.textureHandle) {
                    const SDL_GPUTextureSamplerBinding samplerBinding{batch.textureHandle, linearSampler_};
                    SDL_BindGPUFragmentSamplers(renderPass, 0U, &samplerBinding, 1U);
                    lastTexture = batch.textureHandle;
                }
                hasBoundState = true;
                device::drawGpuIndexedPrimitives(renderPass, batch.indexCount, 1U, batch.firstIndex, 0, 0U);
            }
        } else {
            // Resident fallback path when staging transfer map fails: renders already-resident geometries directly from
            // the persistent resident slab while skipping pending-upload resources.
            for (const RecordedDrawCommand& drawCommand : recordedDrawCommands_) {
                if ((drawCommand.requiresPendingUploads && !uploadBatchRecorded_) ||
                    drawCommand.scissorRectangle.w <= 0 || drawCommand.scissorRectangle.h <= 0 ||
                    drawCommand.vertexBuffer == nullptr || drawCommand.indexBuffer == nullptr) {
                    continue;
                }
                SDL_SetGPUScissor(renderPass, &drawCommand.scissorRectangle);
                const InterfaceVertexUniforms vertexUniforms{
                    .projectionMatrix = drawCommand.projectionMatrix,
                    .translationAndFlags =
                        glm::vec4{drawCommand.translationX, drawCommand.translationY, drawCommand.hasTextureFlag, 0.0f},
                };
                SDL_PushGPUVertexUniformData(commandBuffer, 0U, &vertexUniforms, sizeof(vertexUniforms));
                const InterfaceFragmentUniforms fragmentUniforms{
                    .flags = glm::vec4{drawCommand.hasTextureFlag, displayOutputModeValue, sdrPaperWhiteNitsValue,
                                       edrPaperWhiteScaleValue},
                };
                SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));
                const SDL_GPUTextureSamplerBinding samplerBinding{drawCommand.textureHandle, linearSampler_};
                SDL_BindGPUFragmentSamplers(renderPass, 0U, &samplerBinding, 1U);
                const SDL_GPUBufferBinding vertexBinding{drawCommand.vertexBuffer, drawCommand.vertexByteOffset};
                SDL_BindGPUVertexBuffers(renderPass, 0U, &vertexBinding, 1U);
                const SDL_GPUBufferBinding indexBinding{drawCommand.indexBuffer, drawCommand.indexByteOffset};
                SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
                device::drawGpuIndexedPrimitives(renderPass, drawCommand.indexCount, 1U, 0U, 0, 0U);
            }
        }
        SDL_EndGPURenderPass(renderPass);
        return batchedUploadSucceeded &&
               (uploadBatchRecorded_ || (pendingBufferBytes_.empty() && pendingTextureBytes_.empty()));
    }
    return false;
}

} // namespace derivean::render::interfaceBackend
