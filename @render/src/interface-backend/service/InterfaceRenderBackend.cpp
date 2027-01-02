#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include <cstddef>

namespace derivean::render::interfaceBackend {

InterfaceRenderBackend::~InterfaceRenderBackend() {
    shutdown();
}

bool InterfaceRenderBackend::initialize(const device::GraphicsDevice& graphicsDevice) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    uploadRing_ = &graphicsDevice.unifiedMemoryUploadRing();
    linearSampler_ = graphicsDevice.linearClampSampler();
    if (gpuDevice_ == nullptr || uploadRing_ == nullptr || linearSampler_ == nullptr) {
        return false;
    }

    const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
    interfacePipeline_ = graphicsDevice.acquireCachedGraphicsPipeline(
        "ui/interfaceOverlay", colorFormat, [&](SDL_GPUDevice* gpuDevice) -> SDL_GPUGraphicsPipeline* {
            SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/ui/InterfaceOverlay.vert",
                .shaderStage = SDL_GPU_SHADERSTAGE_VERTEX,
                .samplerCount = 0U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
                .resourcePath = "shader/ui/InterfaceOverlay.frag",
                .shaderStage = SDL_GPU_SHADERSTAGE_FRAGMENT,
                .samplerCount = 1U,
                .storageBufferCount = 0U,
                .uniformBufferCount = 1U,
            });
            if (vertexShader == nullptr || fragmentShader == nullptr) {
                if (vertexShader != nullptr) {
                    SDL_ReleaseGPUShader(gpuDevice, vertexShader);
                }
                if (fragmentShader != nullptr) {
                    SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
                }
                return nullptr;
            }

            SDL_GPUVertexBufferDescription vertexBufferDescription{};
            vertexBufferDescription.slot = 0;
            vertexBufferDescription.pitch = sizeof(Rml::Vertex);
            vertexBufferDescription.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

            SDL_GPUVertexAttribute attributes[3]{};
            attributes[0] = {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2,
                             static_cast<Uint32>(offsetof(Rml::Vertex, position))};
            attributes[1] = {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_UBYTE4_NORM,
                             static_cast<Uint32>(offsetof(Rml::Vertex, colour))};
            attributes[2] = {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2,
                             static_cast<Uint32>(offsetof(Rml::Vertex, tex_coord))};

            SDL_GPUColorTargetDescription colorTarget{};
            colorTarget.format = colorFormat;
            colorTarget.blend_state.enable_blend = true;
            colorTarget.blend_state.src_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_color_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.color_blend_op = SDL_GPU_BLENDOP_ADD;
            colorTarget.blend_state.src_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE;
            colorTarget.blend_state.dst_alpha_blendfactor = SDL_GPU_BLENDFACTOR_ONE_MINUS_SRC_ALPHA;
            colorTarget.blend_state.alpha_blend_op = SDL_GPU_BLENDOP_ADD;

            SDL_GPUGraphicsPipelineCreateInfo pipelineCreateDescription{};
            pipelineCreateDescription.vertex_shader = vertexShader;
            pipelineCreateDescription.fragment_shader = fragmentShader;
            pipelineCreateDescription.vertex_input_state.vertex_buffer_descriptions = &vertexBufferDescription;
            pipelineCreateDescription.vertex_input_state.num_vertex_buffers = 1;
            pipelineCreateDescription.vertex_input_state.vertex_attributes = attributes;
            pipelineCreateDescription.vertex_input_state.num_vertex_attributes = 3;
            pipelineCreateDescription.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
            pipelineCreateDescription.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
            pipelineCreateDescription.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_NONE;
            pipelineCreateDescription.target_info.color_target_descriptions = &colorTarget;
            pipelineCreateDescription.target_info.num_color_targets = 1;
            pipelineCreateDescription.target_info.has_depth_stencil_target = false;

            SDL_GPUGraphicsPipeline* pipeline = SDL_CreateGPUGraphicsPipeline(gpuDevice, &pipelineCreateDescription);
            SDL_ReleaseGPUShader(gpuDevice, vertexShader);
            SDL_ReleaseGPUShader(gpuDevice, fragmentShader);
            return pipeline;
        });

    const std::uint8_t whitePixel[4] = {255, 255, 255, 255};
    fallbackWhiteTexture_ = graphicsDevice.createTextureRgba8(whitePixel, 1U, 1U);
    return interfacePipeline_ != nullptr && fallbackWhiteTexture_ != nullptr;
}

void InterfaceRenderBackend::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    geometries_.clear();
    for (const CompiledGpuTexture& texture : textures_.values()) {
        SDL_ReleaseGPUTexture(gpuDevice_, texture.texture);
    }
    textures_.clear();
    clearPendingUploads();
    recordedDrawCommands_.clear();
    batchedVertices_.clear();
    batchedIndices_.clear();
    batchedDrawCommands_.clear();
    freeResidentVertexRanges_.clear();
    freeResidentIndexRanges_.clear();
    deferredFreeResidentRanges_.clear();
    releaseDeferredResources();
    uploadBatchRecorded_ = false;
    textureGenerationFailed_ = false;
    geometryCompilationFailed_ = false;
    releasedGeometrySinceSubmission_ = false;
    if (residentVertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, residentVertexBuffer_);
        residentVertexBuffer_ = nullptr;
    }
    if (residentIndexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, residentIndexBuffer_);
        residentIndexBuffer_ = nullptr;
    }
    if (batchedVertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, batchedVertexBuffer_);
        batchedVertexBuffer_ = nullptr;
    }
    if (batchedIndexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, batchedIndexBuffer_);
        batchedIndexBuffer_ = nullptr;
    }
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
    stagingCapacityBytes_ = 0U;
    residentVertexCapacityBytes_ = residentIndexCapacityBytes_ = 0U;
    batchedVertexCapacityBytes_ = batchedIndexCapacityBytes_ = 0U;
    residentSlabGeneration_ = 0U;
    uploadRing_ = nullptr;
    gpuDevice_ = nullptr;
}

} // namespace derivean::render::interfaceBackend
