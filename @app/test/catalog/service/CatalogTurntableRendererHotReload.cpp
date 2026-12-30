#include "service/CatalogTurntableRenderer.hpp"

#include "fn/CatalogTurntablePipelines.hpp"

#include <algorithm>
#include <cstring>

namespace derivean::application::catalog {
namespace {

constexpr std::uint32_t geometrySampleByteStride = 64U;
constexpr std::uint32_t volumeModeLandformStack = 1U;
constexpr std::uint32_t volumeModePrismaticColumns = 2U;
constexpr CatalogComputePipelineLayout bakeVolumeLayout{0U, 1U, 1U, 0U, 2U};
constexpr CatalogComputePipelineLayout raymarchLayout{1U, 0U, 0U, 1U, 2U};
constexpr CatalogComputePipelineLayout resolveLandformLayout{0U, 1U, 0U, 1U, 2U};
constexpr CatalogComputePipelineLayout resolveColumnsLayout{0U, 0U, 0U, 1U, 2U};

[[nodiscard]] bool areStratigraphyRecordsEqual(const render::sparseSdf::GpuColumnStratigraphyRecord& left,
                                               const render::sparseSdf::GpuColumnStratigraphyRecord& right) noexcept {
    if (left.header != right.header) {
        return false;
    }
    const std::uint32_t activeCount = std::min(left.header.x, render::sparseSdf::sparseSdfMaximumHorizons);
    for (std::uint32_t horizonIndex = 0U; horizonIndex < activeCount; ++horizonIndex) {
        const auto& leftHorizon = left.horizons[horizonIndex];
        const auto& rightHorizon = right.horizons[horizonIndex];
        if (leftHorizon.depthThicknessHardnessBrittleness != rightHorizon.depthThicknessHardnessBrittleness ||
            leftHorizon.linearAlbedoRed != rightHorizon.linearAlbedoRed ||
            leftHorizon.linearAlbedoGreen != rightHorizon.linearAlbedoGreen ||
            leftHorizon.linearAlbedoBlue != rightHorizon.linearAlbedoBlue ||
            leftHorizon.packedMetadata != rightHorizon.packedMetadata) {
            return false;
        }
    }
    return true;
}

} // namespace

bool CatalogTurntableRenderer::ensureGeometrySampleBufferCapacity(std::uint32_t viewportWidthPixels,
                                                                  std::uint32_t viewportHeightPixels) {
    const std::uint32_t requiredPixels = viewportWidthPixels * viewportHeightPixels;
    if (geometrySampleBuffer_ != nullptr && requiredPixels <= geometrySampleCapacityPixels_) {
        return true;
    }
    if (geometrySampleBuffer_ != nullptr) {
        SDL_WaitForGPUIdle(gpuDevice_);
        SDL_ReleaseGPUBuffer(gpuDevice_, geometrySampleBuffer_);
        geometrySampleBuffer_ = nullptr;
        geometrySampleCapacityPixels_ = 0U;
    }
    SDL_GPUBufferCreateInfo bufferCreateDescription{};
    bufferCreateDescription.usage =
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ;
    bufferCreateDescription.size = requiredPixels * geometrySampleByteStride;
    geometrySampleBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &bufferCreateDescription);
    if (geometrySampleBuffer_ == nullptr) {
        return false;
    }
    geometrySampleCapacityPixels_ = requiredPixels;
    return true;
}

bool CatalogTurntableRenderer::uploadStratigraphyIfNeeded(
    SDL_GPUCommandBuffer* commandBuffer, const render::sparseSdf::GpuColumnStratigraphyRecord& stratigraphy) {
    if (stratigraphyUploaded_ && areStratigraphyRecordsEqual(uploadedStratigraphy_, stratigraphy)) {
        return true;
    }
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, stratigraphyTransferBuffer_, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    std::memcpy(mappedPointer, &stratigraphy, sizeof(stratigraphy));
    SDL_UnmapGPUTransferBuffer(gpuDevice_, stratigraphyTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    SDL_GPUTransferBufferLocation sourceLocation{.transfer_buffer = stratigraphyTransferBuffer_, .offset = 0U};
    SDL_GPUBufferRegion destinationRegion{
        .buffer = stratigraphyBuffer_, .offset = 0U, .size = static_cast<Uint32>(sizeof(stratigraphy))};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, true);
    SDL_EndGPUCopyPass(copyPass);
    uploadedStratigraphy_ = stratigraphy;
    stratigraphyUploaded_ = true;
    return true;
}

bool CatalogTurntableRenderer::ensureVolumeBakeAndResolvePipelines(std::uint32_t volumeMode,
                                                                   std::string& errorMessageOut) {
    if (bakeVolumePipeline_ == nullptr) {
        bakeVolumePipeline_ = createCatalogComputePipeline(gpuDevice_, activeBakeVolumeBytecode_, bakeVolumeLayout,
                                                           "BakeVolume", errorMessageOut);
        if (bakeVolumePipeline_ == nullptr) {
            return false;
        }
    }
    if (volumeMode == volumeModeLandformStack && resolveLandformPipeline_ == nullptr) {
        resolveLandformPipeline_ = createCatalogComputePipeline(
            gpuDevice_, activeResolveLandformBytecode_, resolveLandformLayout, "ResolveLandform", errorMessageOut);
        if (resolveLandformPipeline_ == nullptr) {
            return false;
        }
    }
    if (volumeMode == volumeModePrismaticColumns && resolveColumnsPipeline_ == nullptr) {
        resolveColumnsPipeline_ = createCatalogComputePipeline(gpuDevice_, activeResolveColumnsBytecode_,
                                                               resolveColumnsLayout, "ResolveColumns", errorMessageOut);
        if (resolveColumnsPipeline_ == nullptr) {
            return false;
        }
    }
    return true;
}

bool CatalogTurntableRenderer::applyHotReload(const CatalogShaderCompileOutcome& compileOutcome,
                                              std::string& errorMessageOut) {
    if (!compileOutcome.succeeded || gpuDevice_ == nullptr) {
        errorMessageOut = compileOutcome.diagnosticMessage;
        return false;
    }
    SDL_GPUComputePipeline* nextBake = nullptr;
    SDL_GPUComputePipeline* nextRaymarch = nullptr;
    SDL_GPUComputePipeline* nextResolve = nullptr;
    SDL_GPUComputePipeline* nextResolveColumns = nullptr;
    SDL_GPUGraphicsPipeline* nextShade = nullptr;
    auto releasePartial = [&]() noexcept {
        for (SDL_GPUComputePipeline* pipeline : {nextBake, nextRaymarch, nextResolve, nextResolveColumns}) {
            if (pipeline != nullptr) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, pipeline);
            }
        }
    };

    if (compileOutcome.recompiledBakeVolume) {
        nextBake = createCatalogComputePipeline(gpuDevice_, compileOutcome.bakeVolumeBytecode, bakeVolumeLayout,
                                                "BakeVolume", errorMessageOut);
        if (nextBake == nullptr) {
            return false;
        }
    }
    if (compileOutcome.recompiledRaymarch) {
        nextRaymarch = createCatalogComputePipeline(gpuDevice_, compileOutcome.raymarchBytecode, raymarchLayout,
                                                    "Raymarch", errorMessageOut);
        if (nextRaymarch == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledResolveLandform) {
        nextResolve = createCatalogComputePipeline(gpuDevice_, compileOutcome.resolveLandformBytecode,
                                                   resolveLandformLayout, "ResolveLandform", errorMessageOut);
        if (nextResolve == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledResolveColumns) {
        nextResolveColumns = createCatalogComputePipeline(gpuDevice_, compileOutcome.resolveColumnsBytecode,
                                                          resolveColumnsLayout, "ResolveColumns", errorMessageOut);
        if (nextResolveColumns == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledVertex || compileOutcome.recompiledShadeFragment) {
        const auto& vertexBytes =
            compileOutcome.recompiledVertex ? compileOutcome.vertexBytecode : activeVertexBytecode_;
        const auto& shadeBytes =
            compileOutcome.recompiledShadeFragment ? compileOutcome.shadeFragmentBytecode : activeShadeBytecode_;
        nextShade = createCatalogShadeGraphicsPipeline(gpuDevice_, colorTargetFormat_, vertexBytes, shadeBytes,
                                                       errorMessageOut);
        if (nextShade == nullptr) {
            releasePartial();
            return false;
        }
    }

    SDL_WaitForGPUIdle(gpuDevice_);
    if (nextBake != nullptr) {
        if (bakeVolumePipeline_ != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, bakeVolumePipeline_);
        }
        bakeVolumePipeline_ = nextBake;
        activeBakeVolumeBytecode_ = compileOutcome.bakeVolumeBytecode;
        bakedVolumeValid_ = false;
    }
    if (nextRaymarch != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, raymarchPipeline_);
        raymarchPipeline_ = nextRaymarch;
        activeRaymarchBytecode_ = compileOutcome.raymarchBytecode;
        bakedVolumeValid_ = false;
    }
    if (nextResolve != nullptr) {
        if (resolveLandformPipeline_ != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, resolveLandformPipeline_);
        }
        resolveLandformPipeline_ = nextResolve;
        activeResolveLandformBytecode_ = compileOutcome.resolveLandformBytecode;
        bakedVolumeValid_ = false;
    }
    if (nextResolveColumns != nullptr) {
        if (resolveColumnsPipeline_ != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, resolveColumnsPipeline_);
        }
        resolveColumnsPipeline_ = nextResolveColumns;
        activeResolveColumnsBytecode_ = compileOutcome.resolveColumnsBytecode;
        bakedVolumeValid_ = false;
    }
    if (nextShade != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, shadePipeline_);
        shadePipeline_ = nextShade;
        if (compileOutcome.recompiledVertex) {
            activeVertexBytecode_ = compileOutcome.vertexBytecode;
        }
        if (compileOutcome.recompiledShadeFragment) {
            activeShadeBytecode_ = compileOutcome.shadeFragmentBytecode;
        }
    }
    return true;
}

} // namespace derivean::application::catalog
