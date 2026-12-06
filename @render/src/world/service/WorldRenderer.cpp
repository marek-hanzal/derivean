#include "world/service/WorldRenderer.hpp"

#include "voxel/type/SurfaceVertex.hpp"
#include "world/type/WorldFragmentUniforms.hpp"
#include "world/type/WorldVertexUniforms.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdio>
#include <cstring>

namespace derivean::render::world {

WorldRenderer::~WorldRenderer() {
    shutdown();
}

bool WorldRenderer::initialize(const device::GraphicsDevice& graphicsDevice) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    if (gpuDevice_ == nullptr) {
        return false;
    }

    SDL_GPUShader* vertexShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
        "shader/world/VoxelSurface.vert",
        SDL_GPU_SHADERSTAGE_VERTEX,
        0U,
        1U,
    });
    SDL_GPUShader* fragmentShader = graphicsDevice.createEmbeddedShader(device::ShaderLoadSpecification{
        "shader/world/VoxelSurface.frag",
        SDL_GPU_SHADERSTAGE_FRAGMENT,
        0U,
        1U,
    });
    if (vertexShader == nullptr || fragmentShader == nullptr) {
        if (vertexShader != nullptr) SDL_ReleaseGPUShader(gpuDevice_, vertexShader);
        if (fragmentShader != nullptr) SDL_ReleaseGPUShader(gpuDevice_, fragmentShader);
        return false;
    }

    SDL_GPUVertexBufferDescription vertexBufferDescription{};
    vertexBufferDescription.slot = 0;
    vertexBufferDescription.pitch = sizeof(engine::voxel::SurfaceVertex);
    vertexBufferDescription.input_rate = SDL_GPU_VERTEXINPUTRATE_VERTEX;

    SDL_GPUVertexAttribute attributes[7]{};
    attributes[0] = {0, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, positionX))};
    attributes[1] = {1, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT3, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, normalX))};
    attributes[2] = {2, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, temperatureKelvin))};
    attributes[3] = {3, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, elevationOffsetMeters))};
    attributes[4] = {4, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, flowSpeedMetersPerSecond))};
    attributes[5] = {5, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, ambientOcclusionFactor))};
    attributes[6] = {6, 0, SDL_GPU_VERTEXELEMENTFORMAT_FLOAT2, static_cast<Uint32>(offsetof(engine::voxel::SurfaceVertex, cellCoordinateU))};

    SDL_GPUColorTargetDescription colorTargetDescription{};
    colorTargetDescription.format = graphicsDevice.swapchainFormat();

    SDL_GPUGraphicsPipelineCreateInfo pipelineInfo{};
    pipelineInfo.vertex_shader = vertexShader;
    pipelineInfo.fragment_shader = fragmentShader;
    pipelineInfo.vertex_input_state.vertex_buffer_descriptions = &vertexBufferDescription;
    pipelineInfo.vertex_input_state.num_vertex_buffers = 1;
    pipelineInfo.vertex_input_state.vertex_attributes = attributes;
    pipelineInfo.vertex_input_state.num_vertex_attributes = 7;
    pipelineInfo.primitive_type = SDL_GPU_PRIMITIVETYPE_TRIANGLELIST;
    pipelineInfo.rasterizer_state.fill_mode = SDL_GPU_FILLMODE_FILL;
    pipelineInfo.rasterizer_state.cull_mode = SDL_GPU_CULLMODE_BACK;
    pipelineInfo.rasterizer_state.front_face = SDL_GPU_FRONTFACE_COUNTER_CLOCKWISE;
    pipelineInfo.depth_stencil_state.compare_op = SDL_GPU_COMPAREOP_GREATER_OR_EQUAL; // Reversed-Z
    pipelineInfo.depth_stencil_state.enable_depth_test = true;
    pipelineInfo.depth_stencil_state.enable_depth_write = true;
    pipelineInfo.target_info.color_target_descriptions = &colorTargetDescription;
    pipelineInfo.target_info.num_color_targets = 1;
    pipelineInfo.target_info.has_depth_stencil_target = true;
    pipelineInfo.target_info.depth_stencil_format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;

    surfacePipeline_ = SDL_CreateGPUGraphicsPipeline(gpuDevice_, &pipelineInfo);
    SDL_ReleaseGPUShader(gpuDevice_, vertexShader);
    SDL_ReleaseGPUShader(gpuDevice_, fragmentShader);

    if (surfacePipeline_ == nullptr) {
        std::fprintf(stderr, "[render] Failed to create WorldRenderer pipeline: %s\n", SDL_GetError());
        return false;
    }
    return true;
}

void WorldRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    if (surfacePipeline_ != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, surfacePipeline_);
        surfacePipeline_ = nullptr;
    }
    if (vertexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, vertexBuffer_);
        vertexBuffer_ = nullptr;
    }
    if (indexBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, indexBuffer_);
        indexBuffer_ = nullptr;
    }
    if (stagingBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer_);
        stagingBuffer_ = nullptr;
    }
    vertexBufferCapacityBytes_ = 0;
    indexBufferCapacityBytes_ = 0;
    stagingBufferCapacityBytes_ = 0;
    uploadedIndexCount_ = 0;
    gpuDevice_ = nullptr;
}

bool WorldRenderer::ensureBufferCapacities(std::uint32_t requiredVertexBytes, std::uint32_t requiredIndexBytes) {
    if (requiredVertexBytes > vertexBufferCapacityBytes_) {
        if (vertexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice_, vertexBuffer_);
        }
        const std::uint32_t allocatedBytes = std::max(requiredVertexBytes * 2U, 1024U * 1024U);
        SDL_GPUBufferCreateInfo bufferInfo{SDL_GPU_BUFFERUSAGE_VERTEX, allocatedBytes, 0};
        vertexBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &bufferInfo);
        if (vertexBuffer_ == nullptr) {
            vertexBufferCapacityBytes_ = 0;
            return false;
        }
        vertexBufferCapacityBytes_ = allocatedBytes;
    }

    if (requiredIndexBytes > indexBufferCapacityBytes_) {
        if (indexBuffer_ != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice_, indexBuffer_);
        }
        const std::uint32_t allocatedBytes = std::max(requiredIndexBytes * 2U, 512U * 1024U);
        SDL_GPUBufferCreateInfo bufferInfo{SDL_GPU_BUFFERUSAGE_INDEX, allocatedBytes, 0};
        indexBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &bufferInfo);
        if (indexBuffer_ == nullptr) {
            indexBufferCapacityBytes_ = 0;
            return false;
        }
        indexBufferCapacityBytes_ = allocatedBytes;
    }

    const std::uint32_t requiredTotalStagingBytes = requiredVertexBytes + requiredIndexBytes;
    if (requiredTotalStagingBytes > stagingBufferCapacityBytes_) {
        if (stagingBuffer_ != nullptr) {
            SDL_ReleaseGPUTransferBuffer(gpuDevice_, stagingBuffer_);
        }
        const std::uint32_t allocatedBytes = std::max(requiredTotalStagingBytes * 2U, 2U * 1024U * 1024U);
        SDL_GPUTransferBufferCreateInfo transferInfo{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, allocatedBytes, 0};
        stagingBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferInfo);
        if (stagingBuffer_ == nullptr) {
            stagingBufferCapacityBytes_ = 0;
            return false;
        }
        stagingBufferCapacityBytes_ = allocatedBytes;
    }
    return true;
}

bool WorldRenderer::uploadSurfaceMesh(
    SDL_GPUCommandBuffer* commandBuffer,
    const engine::voxel::SurfaceMeshData& meshData
) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || meshData.activeVertexCount == 0U || meshData.activeIndexCount == 0U) {
        uploadedIndexCount_ = 0;
        return true;
    }

    const std::uint32_t vertexByteCount =
        static_cast<std::uint32_t>(meshData.activeVertexCount * sizeof(engine::voxel::SurfaceVertex));
    const std::uint32_t indexByteCount =
        static_cast<std::uint32_t>(meshData.activeIndexCount * sizeof(std::uint32_t));
    if (!ensureBufferCapacities(vertexByteCount, indexByteCount)) {
        return false;
    }

    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, stagingBuffer_, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    auto* bytePointer = static_cast<std::uint8_t*>(mappedPointer);
    std::memcpy(bytePointer, meshData.vertices.data(), vertexByteCount);
    std::memcpy(bytePointer + vertexByteCount, meshData.indices.data(), indexByteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stagingBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    SDL_GPUTransferBufferLocation vertexSource{stagingBuffer_, 0U};
    SDL_GPUBufferRegion vertexDestination{vertexBuffer_, 0U, vertexByteCount};
    SDL_UploadToGPUBuffer(copyPass, &vertexSource, &vertexDestination, true);

    SDL_GPUTransferBufferLocation indexSource{stagingBuffer_, vertexByteCount};
    SDL_GPUBufferRegion indexDestination{indexBuffer_, 0U, indexByteCount};
    SDL_UploadToGPUBuffer(copyPass, &indexSource, &indexDestination, true);
    SDL_EndGPUCopyPass(copyPass);

    uploadedIndexCount_ = meshData.activeIndexCount;
    return true;
}

void WorldRenderer::drawSurfaceMesh(
    SDL_GPUCommandBuffer* commandBuffer,
    SDL_GPUTexture* colorTargetTexture,
    SDL_GPUTexture* depthTargetTexture,
    const glm::mat4& viewProjectionMatrix,
    engine::camera::ViewMode activeViewMode,
    engine::camera::DiagnosticRenderMode activeRenderMode,
    float elevationHalfRangeMeters,
    float flowSpeedScaleMetersPerSecond,
    const glm::vec3& shadingDirectionUnit
) const {
    if (commandBuffer == nullptr || colorTargetTexture == nullptr || depthTargetTexture == nullptr) {
        return;
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.015f, 0.014f, 0.022f, 1.0f}; // Deep vacuum space background (Year 0, zero atmosphere)
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = depthTargetTexture;
    depthTarget.clear_depth = 0.0f; // Reversed-Z far plane
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, &depthTarget);
    if (uploadedIndexCount_ > 0U && surfacePipeline_ != nullptr) {
        SDL_BindGPUGraphicsPipeline(renderPass, surfacePipeline_);

        WorldVertexUniforms vertexUniforms{};
        vertexUniforms.viewProjectionMatrix = viewProjectionMatrix;
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &vertexUniforms, sizeof(vertexUniforms));

        WorldFragmentUniforms fragmentUniforms{};
        fragmentUniforms.renderParameters = glm::vec4{
            static_cast<float>(static_cast<std::uint8_t>(activeRenderMode)),
            elevationHalfRangeMeters,
            flowSpeedScaleMetersPerSecond,
            activeViewMode == engine::camera::ViewMode::OrbitalGlobe ? 1.0f : 0.0f,
        };
        fragmentUniforms.cameraDirection = glm::vec4{shadingDirectionUnit, 0.0f};
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &fragmentUniforms, sizeof(fragmentUniforms));

        SDL_GPUBufferBinding vertexBinding{vertexBuffer_, 0U};
        SDL_BindGPUVertexBuffers(renderPass, 0U, &vertexBinding, 1U);
        SDL_GPUBufferBinding indexBinding{indexBuffer_, 0U};
        SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_32BIT);
        SDL_DrawGPUIndexedPrimitives(renderPass, uploadedIndexCount_, 1U, 0U, 0, 0U);
    }
    SDL_EndGPURenderPass(renderPass);
}

} // namespace derivean::render::world
