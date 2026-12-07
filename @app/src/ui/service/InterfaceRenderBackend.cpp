// Owns the RmlUi pipeline, GPU handles and draw recording for one SDL_GPU HUD context (369 lines).
#include "ui/service/InterfaceRenderBackend.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstring>
#include <glm/gtc/matrix_transform.hpp>
#include <glm/vec4.hpp>

namespace derivean::application::ui {

namespace {

struct InterfaceVertexUniforms {
    glm::mat4 projectionMatrix{1.0f};
    glm::vec4 translationAndFlags{0.0f};
};

struct InterfaceFragmentUniforms {
    glm::vec4 flags{0.0f};
};

} // namespace

InterfaceRenderBackend::~InterfaceRenderBackend() {
    shutdown();
}

bool InterfaceRenderBackend::initialize(const render::device::GraphicsDevice& graphicsDevice) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    linearSampler_ = graphicsDevice.linearClampSampler();
    if (gpuDevice_ == nullptr || linearSampler_ == nullptr) {
        return false;
    }

    const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
    interfacePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "ui/interfaceOverlay",
        colorFormat,
        [&](SDL_GPUDevice* device) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader(render::device::ShaderLoadSpecification{
                .resourcePath = "shader/ui/InterfaceOverlay.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(render::device::ShaderLoadSpecification{
                .resourcePath = "shader/ui/InterfaceOverlay.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 1U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            if (vertexShader == nullptr || fragmentShader == nullptr) {
                if (vertexShader != nullptr) SDL_ReleaseGPUShader(device, vertexShader);
                if (fragmentShader != nullptr) SDL_ReleaseGPUShader(device, fragmentShader);
                return nullptr;
            }

            SDL_GPUVertexBufferDescription vertexBufferDescription{};
            vertexBufferDescription.slot = 0;
            vertexBufferDescription.pitch = sizeof(Rml::Vertex);
            vertexBufferDescription.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

            SDL_GPUVertexAttribute attributes[3]{};
            attributes[0] = {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2, static_cast<Uint32>(offsetof(Rml::Vertex, position))};
            attributes[1] = {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UBYTE4_NORM, static_cast<Uint32>(offsetof(Rml::Vertex, colour))};
            attributes[2] = {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2, static_cast<Uint32>(offsetof(Rml::Vertex, tex_coord))};

            SDL_GPUColorTargetDescription colorTarget{};
            colorTarget.format = colorFormat;
            colorTarget.blend_state.enable_blend = true;
            colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

            SDL_GPUGraphicsPipelineCreateInfo pipelineInfo{};
            pipelineInfo.vertex_shader = vertexShader;
            pipelineInfo.fragment_shader = fragmentShader;
            pipelineInfo.vertex_input_state.vertex_buffer_descriptions = &vertexBufferDescription;
            pipelineInfo.vertex_input_state.num_vertex_buffers = 1;
            pipelineInfo.vertex_input_state.vertex_attributes = attributes;
            pipelineInfo.vertex_input_state.num_vertex_attributes = 3;
            pipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipelineInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipelineInfo.target_info.color_target_descriptions = &colorTarget;
            pipelineInfo.target_info.num_color_targets = 1;
            pipelineInfo.target_info.has_depth_stencil_target = false;

            SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(device, &pipelineInfo);
            SDL_ReleaseGPUShader(device, vertexShader);
            SDL_ReleaseGPUShader(device, fragmentShader);
            return pipeline;
        }
    );

    const std::uint8_t whitePixel[4] = {255, 255, 255, 255};
    fallbackWhiteTexture_ = graphicsDevice.createTextureRgba8(whitePixel, 1U, 1U);
    return interfacePipeline_ != nullptr && fallbackWhiteTexture_ != nullptr;
}

void InterfaceRenderBackend::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    for (const auto& [handle, geometry] : geometries_) {
        if (geometry.vertexBuffer != nullptr) SDL_ReleaseGPUBuffer(gpuDevice_, geometry.vertexBuffer);
        if (geometry.indexBuffer != nullptr) SDL_ReleaseGPUBuffer(gpuDevice_, geometry.indexBuffer);
    }
    geometries_.clear();
    for (const auto& [handle, texture] : textures_) {
        SDL_ReleaseGPUTexture(gpuDevice_, texture.texture);
    }
    textures_.clear();
    clearPendingUploads();
    recordedDrawCommands_.clear();
    releaseDeferredResources();
    uploadBatchRecorded_ = false;
    if (stagingTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingTransferBuffer_);
        stagingTransferBuffer_ = nullptr;
    }
    if (fallbackWhiteTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, fallbackWhiteTexture_);
        fallbackWhiteTexture_ = nullptr;
    }
    // Pipeline handle is owned by GraphicsDevice's pipeline cache.
    interfacePipeline_ = nullptr;
    stagingCapacityBytes_ = 0;
    gpuDevice_ = nullptr;
}

void InterfaceRenderBackend::beginFrameRecording(std::uint32_t viewportWidthPixels, std::uint32_t viewportHeightPixels) {
    viewportWidthPixels_ = std::max<std::uint32_t>(viewportWidthPixels, 1U);
    viewportHeightPixels_ = std::max<std::uint32_t>(viewportHeightPixels, 1U);
    projectionMatrix_ = glm::ortho(
        0.0f,
        static_cast<float>(viewportWidthPixels_),
        static_cast<float>(viewportHeightPixels_),
        0.0f,
        -1.0f,
        1.0f
    );
    scissorEnabled_ = false;
    activeScissorRectangle_ = SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)};
    recordedDrawCommands_.clear();
}

Rml::CompiledGeometryHandle InterfaceRenderBackend::CompileGeometry(
    Rml::Span<const Rml::Vertex> vertices,
    Rml::Span<const int> indices
) {
    if (gpuDevice_ == nullptr || vertices.empty() || indices.empty()) {
        return 0;
    }
    const std::size_t vertexSize = vertices.size() * sizeof(Rml::Vertex);
    const std::size_t indexSize = indices.size() * sizeof(int);
    if (!canQueueUpload(vertexSize + indexSize)) {
        return 0;
    }
    const auto vertexByteCount = static_cast<std::uint32_t>(vertexSize);
    const auto indexByteCount = static_cast<std::uint32_t>(indexSize);

    SDL_GPUBufferCreateInfo vertexInfo{SDL_GPU_BUFFERUSAGE_VERTEX, vertexByteCount, 0};
    SDL_GPUBufferCreateInfo indexInfo{SDL_GPU_BUFFERUSAGE_INDEX, indexByteCount, 0};
    SDL_GPUBuffer* vertexBuffer = SDL_CreateGPUBuffer(gpuDevice_, &vertexInfo);
    SDL_GPUBuffer* indexBuffer = SDL_CreateGPUBuffer(gpuDevice_, &indexInfo);
    if (vertexBuffer == nullptr || indexBuffer == nullptr) {
        if (vertexBuffer != nullptr) SDL_ReleaseGPUBuffer(gpuDevice_, vertexBuffer);
        if (indexBuffer != nullptr) SDL_ReleaseGPUBuffer(gpuDevice_, indexBuffer);
        return 0;
    }

    const Rml::CompiledGeometryHandle assignedHandle = nextGeometryHandle_++;
    const std::uint32_t vertexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
    pendingBufferBytes_.resize(vertexOffset + vertexByteCount);
    std::memcpy(pendingBufferBytes_.data() + vertexOffset, vertices.data(), vertexByteCount);
    pendingBufferUploads_.push_back(PendingBufferUpload{vertexBuffer, assignedHandle, vertexOffset, vertexByteCount});

    const std::uint32_t indexOffset = static_cast<std::uint32_t>(pendingBufferBytes_.size());
    pendingBufferBytes_.resize(indexOffset + indexByteCount);
    std::memcpy(pendingBufferBytes_.data() + indexOffset, indices.data(), indexByteCount);
    pendingBufferUploads_.push_back(PendingBufferUpload{indexBuffer, assignedHandle, indexOffset, indexByteCount});

    geometries_[assignedHandle] = CompiledGpuGeometry{
        vertexBuffer,
        indexBuffer,
        static_cast<std::uint32_t>(indices.size()),
    };
    return assignedHandle;
}

void InterfaceRenderBackend::RenderGeometry(
    Rml::CompiledGeometryHandle geometryHandle,
    Rml::Vector2f translationPixels,
    Rml::TextureHandle textureHandle
) {
    const auto geometryIterator = geometries_.find(geometryHandle);
    if (geometryIterator == geometries_.end()) {
        return;
    }
    SDL_GPUTexture* boundTexture = fallbackWhiteTexture_;
    bool requiresPendingUploads = !geometryIterator->second.isUploaded;
    if (textureHandle != 0) {
        const auto textureIterator = textures_.find(textureHandle);
        if (textureIterator == textures_.end()) {
            return;
        }
        boundTexture = textureIterator->second.texture;
        requiresPendingUploads |= !textureIterator->second.isUploaded;
    }

    SDL_Rect scissor = scissorEnabled_
        ? activeScissorRectangle_
        : SDL_Rect{0, 0, static_cast<int>(viewportWidthPixels_), static_cast<int>(viewportHeightPixels_)};
    recordedDrawCommands_.push_back(RecordedDrawCommand{
        geometryIterator->second.vertexBuffer,
        geometryIterator->second.indexBuffer,
        geometryIterator->second.indexCount,
        boundTexture,
        textureHandle != 0 ? 1.0f : 0.0f,
        translationPixels.x,
        translationPixels.y,
        scissor,
        requiresPendingUploads,
    });
}

void InterfaceRenderBackend::ReleaseGeometry(Rml::CompiledGeometryHandle geometryHandle) {
    const auto geometryIterator = geometries_.find(geometryHandle);
    if (geometryIterator == geometries_.end()) {
        return;
    }
    if (geometryIterator->second.vertexBuffer != nullptr) {
        deferredReleaseBuffers_.push_back(geometryIterator->second.vertexBuffer);
    }
    if (geometryIterator->second.indexBuffer != nullptr) {
        deferredReleaseBuffers_.push_back(geometryIterator->second.indexBuffer);
    }
    geometries_.erase(geometryIterator);
}

Rml::TextureHandle InterfaceRenderBackend::LoadTexture(Rml::Vector2i& /*textureDimensions*/, const Rml::String& /*sourcePath*/) {
    return 0;
}

Rml::TextureHandle InterfaceRenderBackend::GenerateTexture(
    Rml::Span<const Rml::byte> sourceBytes,
    Rml::Vector2i sourceDimensions
) {
    if (gpuDevice_ == nullptr || sourceDimensions.x <= 0 || sourceDimensions.y <= 0) {
        return 0;
    }
    const std::uint32_t widthPixels = static_cast<std::uint32_t>(sourceDimensions.x);
    const std::uint32_t heightPixels = static_cast<std::uint32_t>(sourceDimensions.y);
    const std::size_t sourceSize = static_cast<std::size_t>(widthPixels) * heightPixels * 4U;
    if (sourceBytes.size() < sourceSize || !canQueueUpload(sourceSize)) {
        return 0;
    }
    const auto byteCount = static_cast<std::uint32_t>(sourceSize);

    SDL_GPUTextureCreateInfo textureInfo{};
    textureInfo.type = SDL_GPU_TEXTURETYPE_2D;
    textureInfo.format = SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM;
    textureInfo.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER;
    textureInfo.width = widthPixels;
    textureInfo.height = heightPixels;
    textureInfo.layer_count_or_depth = 1;
    textureInfo.num_levels = 1;
    textureInfo.sample_count = SDL_GPU_SAMPLECOUNT_1;

    SDL_GPUTexture* texture = SDL_CreateGPUTexture(gpuDevice_, &textureInfo);
    if (texture == nullptr) {
        return 0;
    }

    const std::uint32_t textureOffset = static_cast<std::uint32_t>(pendingTextureBytes_.size());
    pendingTextureBytes_.resize(textureOffset + byteCount);
    std::memcpy(pendingTextureBytes_.data() + textureOffset, sourceBytes.data(), byteCount);
    const Rml::TextureHandle assignedHandle = nextTextureHandle_++;
    pendingTextureUploads_.push_back(
        PendingTextureUpload{texture, assignedHandle, textureOffset, byteCount, widthPixels, heightPixels}
    );
    textures_[assignedHandle] = CompiledGpuTexture{texture};
    return assignedHandle;
}

void InterfaceRenderBackend::ReleaseTexture(Rml::TextureHandle textureHandle) {
    const auto textureIterator = textures_.find(textureHandle);
    if (textureIterator == textures_.end()) {
        return;
    }
    deferredReleaseTextures_.push_back(textureIterator->second.texture);
    textures_.erase(textureIterator);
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

void InterfaceRenderBackend::uploadAndDrawFrame(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || colorTargetTexture == nullptr) {
        return;
    }

    uploadBatchRecorded_ = recordPendingUploads(commandBuffer);

    if (!recordedDrawCommands_.empty() && interfacePipeline_ != nullptr) {
        SDL_GPUColorTargetInfo colorTarget{};
        colorTarget.texture = colorTargetTexture;
        colorTarget.load_op = SDL_GPU_LOADOP_LOAD;
        colorTarget.store_op = SDL_GPU_STOREOP_STORE;

        SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
        if (renderPass == nullptr) {
            return;
        }
        SDL_BindGPUGraphicsPipeline(renderPass, interfacePipeline_);

        for (const RecordedDrawCommand& drawCommand : recordedDrawCommands_) {
            if ((drawCommand.requiresPendingUploads && !uploadBatchRecorded_) ||
                drawCommand.scissorRectangle.w <= 0 || drawCommand.scissorRectangle.h <= 0) {
                continue;
            }
            SDL_SetGPUScissor(renderPass, &drawCommand.scissorRectangle);

            InterfaceVertexUniforms vertexUniforms{};
            vertexUniforms.projectionMatrix = projectionMatrix_;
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
            SDL_DrawGPUIndexedPrimitives(renderPass, drawCommand.indexCount, 1U, 0U, 0, 0U);
        }
        SDL_EndGPURenderPass(renderPass);
    }
}

} // namespace derivean::application::ui
