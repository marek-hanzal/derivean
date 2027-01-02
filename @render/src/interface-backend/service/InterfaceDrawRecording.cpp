#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include "device/fn/GpuCommandCounters.hpp"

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

} // namespace

void InterfaceRenderBackend::beginFrameRecording(std::uint32_t viewportWidthPixels,
                                                 std::uint32_t viewportHeightPixels) {
    viewportWidthPixels_ = std::max<std::uint32_t>(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max<std::uint32_t>(viewportHeightPixels, 1U);
    projectionMatrix_ = glm::ortho(0.0f, static_cast<float>(viewportWidthPixels_),
                                   static_cast<float>(viewportHeightPixels_), 0.0f, -1.0f, 1.0f);
    activeProjectionMatrix_ = projectionMatrix_;
    scissorEnabled_ = false;
    activeScissorRectangle_ =
        SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)};
    recordedDrawCommands_.clear();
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
    activeProjectionMatrix_ = projectionMatrix_;
    if (transform == nullptr) {
        return;
    }

    glm::mat4 elementTransform{1.0f};
    for (int columnIndex = 0; columnIndex < 4; ++columnIndex) {
        const auto column = transform->GetColumn(columnIndex);
        elementTransform[columnIndex] = {column.x, column.y, column.z, column.w};
    }
    // Rml transforms window coordinates after applying its layout translation.
    activeProjectionMatrix_ *= elementTransform;
}

bool InterfaceRenderBackend::uploadAndDrawFrame(SDL_GPUCommandBuffer* commandBuffer,
                                                SDL_GPUTexture* colorTargetTexture) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || colorTargetTexture == nullptr ||
        geometryCompilationFailed_ || textureGenerationFailed_) {
        return false;
    }

    uploadBatchRecorded_ = recordPendingUploads(commandBuffer);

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

        for (const RecordedDrawCommand& drawCommand : recordedDrawCommands_) {
            if ((drawCommand.requiresPendingUploads && !uploadBatchRecorded_) || drawCommand.scissorRectangle.w <= 0 ||
                drawCommand.scissorRectangle.h <= 0) {
                continue;
            }
            SDL_SetGPUScissor(renderPass, &drawCommand.scissorRectangle);

            InterfaceVertexUniforms vertexUniforms{};
            vertexUniforms.projectionMatrix = drawCommand.projectionMatrix;
            vertexUniforms.translationAndFlags = glm::vec4{
                drawCommand.translationX,
                drawCommand.translationY,
                drawCommand.hasTextureFlag,
                0.0f,
            };
            SDL_PushGPUVertexUniformData(commandBuffer, 0U, &vertexUniforms, sizeof(vertexUniforms));

            InterfaceFragmentUniforms fragmentUniforms{};
            fragmentUniforms.flags = glm::vec4{drawCommand.hasTextureFlag, 0.0f, 0.0f, 0.0f};
            SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));

            SDL_GPUTextureSamplerBinding samplerBinding{drawCommand.textureHandle, linearSampler_};
            SDL_BindGPUFragmentSamplers(renderPass, 0U, &samplerBinding, 1U);

            SDL_GPUBufferBinding vertexBinding{drawCommand.vertexBuffer, 0U};
            SDL_BindGPUVertexBuffers(renderPass, 0U, &vertexBinding, 1U);
            SDL_GPUBufferBinding indexBinding{drawCommand.indexBuffer, 0U};
            SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
            device::drawGpuIndexedPrimitives(renderPass, drawCommand.indexCount, 1U, 0U, 0, 0U);
        }
        SDL_EndGPURenderPass(renderPass);
        return uploadBatchRecorded_ || (pendingBufferBytes_.empty() && pendingTextureBytes_.empty());
    }
    return false;
}

} // namespace derivean::render::interfaceBackend
