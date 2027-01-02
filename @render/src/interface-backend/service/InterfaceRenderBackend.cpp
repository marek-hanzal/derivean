#include "interface-backend/service/InterfaceRenderBackend.hpp"

#include "interface-backend/fn/BuildInterfaceOverlayPipeline.hpp"

#include <cstddef>

namespace derivean::render::interfaceBackend {

InterfaceRenderBackend::~InterfaceRenderBackend() {
    shutdown();
}

bool InterfaceRenderBackend::initialize(const device::GraphicsDevice& graphicsDevice) {
    graphicsDevice_ = &graphicsDevice;
    gpuDevice_ = graphicsDevice.deviceHandle();
    uploadRing_ = &graphicsDevice.unifiedMemoryUploadRing();
    linearSampler_ = graphicsDevice.linearClampSampler();
    if (gpuDevice_ == nullptr || uploadRing_ == nullptr || linearSampler_ == nullptr) {
        graphicsDevice_ = nullptr;
        return false;
    }

    const SDL_GPUTextureFormat colorFormat = graphicsDevice.swapchainFormat();
    interfacePipeline_ = acquireInterfaceOverlayPipeline(graphicsDevice, colorFormat);
    cachedInterfacePipelineFormat_ = (interfacePipeline_ != nullptr) ? colorFormat : SDL_GPU_TEXTUREFORMAT_INVALID;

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
    lastUploadedBatchedVertices_.clear();
    lastUploadedBatchedIndices_.clear();
    batchedDrawCommands_.clear();
    scratchSortedBufferUploadIndices_.clear();
    recycledVertexVectors_.clear();
    recycledIndexVectors_.clear();
    freeResidentVertexRanges_.clear();
    freeResidentIndexRanges_.clear();
    deferredFreeResidentRanges_.clear();
    releaseDeferredResources();
    uploadBatchRecorded_ = false;
    batchedGeometryUploadedValid_ = false;
    batchedGeometryUploadedThisFrame_ = false;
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
    if (batchedGeometryBuffer_ != nullptr) {
        SDL_ReleaseGPUBuffer(gpuDevice_, batchedGeometryBuffer_);
        batchedGeometryBuffer_ = nullptr;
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
    cachedInterfacePipelineFormat_ = SDL_GPU_TEXTUREFORMAT_INVALID;
    stagingCapacityBytes_ = 0U;
    residentVertexCapacityBytes_ = residentIndexCapacityBytes_ = 0U;
    batchedGeometryCapacityBytes_ = batchedGeometryIndexByteOffset_ = 0U;
    residentSlabGeneration_ = 0U;
    uploadRing_ = nullptr;
    graphicsDevice_ = nullptr;
    gpuDevice_ = nullptr;
}

} // namespace derivean::render::interfaceBackend
