// Cohesive CatalogTurntableRenderer lazy resource setup & live hot-reload swap (338 lines): manages turntable
// buffers, hybrid prismatic meshlet pipelines/targets, and atomic swap of all recompiled turntable shader stages.
#include "turntable/fn/CatalogTurntablePipelines.hpp"
#include "turntable/service/CatalogTurntableRenderer.hpp"

#include <algorithm>
#include <cstring>

namespace derivean::catalog {
namespace {

constexpr std::uint32_t geometrySampleByteStride = 64U;
constexpr std::uint32_t volumeModeLandformStack = 1U;
constexpr std::uint32_t volumeModePrismaticColumns = 2U;
constexpr CatalogComputePipelineLayout bakeVolumeLayout{0U, 0U, 1U, 1U, 0U, 2U};
constexpr CatalogComputePipelineLayout raymarchLayout{1U, 0U, 0U, 0U, 1U, 2U};
constexpr CatalogComputePipelineLayout resolveLandformLayout{0U, 0U, 1U, 0U, 1U, 2U};
constexpr CatalogComputePipelineLayout resolveColumnsLayout{2U, 1U, 3U, 0U, 1U, 3U};
constexpr CatalogComputePipelineLayout buildPrismaticColumnsLayout{0U, 0U, 0U, 0U, 3U, 3U};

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

bool CatalogTurntableRenderer::ensurePrismaticMeshletResources(SDL_GPUCommandBuffer* commandBuffer,
                                                               std::uint32_t viewportWidth,
                                                               std::uint32_t viewportHeight) {
    if (prismaticBuffers_.capacityColumnCount == 0U) {
        if (!render::prismaticMeshlets::createPrismaticColumnBufferResources(
                gpuDevice_, render::prismaticMeshlets::catalogPrismaticColumnMaximumCapacity, prismaticBuffers_)) {
            return false;
        }
        prismaticStaticIndexUploaded_ = false;
        prismaticColumnsBuilt_ = false;
    }
    if (!prismaticStaticIndexUploaded_) {
        if (!render::prismaticMeshlets::uploadStaticPrismaticColumnIndexTable(gpuDevice_, commandBuffer,
                                                                              prismaticBuffers_)) {
            return false;
        }
        pendingPrismaticStaticIndexUpload_ = true;
    }
    return ensureCatalogPrismaticColumnTargets(gpuDevice_, viewportWidth, viewportHeight, prismaticTargets_);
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
    if (volumeMode == volumeModePrismaticColumns) {
        if (resolveColumnsPipeline_ == nullptr) {
            resolveColumnsPipeline_ = createCatalogComputePipeline(
                gpuDevice_, activeResolveColumnsBytecode_, resolveColumnsLayout, "ResolveColumns", errorMessageOut);
            if (resolveColumnsPipeline_ == nullptr) {
                return false;
            }
        }
        if (buildPrismaticColumnsPipeline_ == nullptr) {
            buildPrismaticColumnsPipeline_ =
                createCatalogComputePipeline(gpuDevice_, activeBuildPrismaticColumnsBytecode_,
                                             buildPrismaticColumnsLayout, "BuildPrismaticColumns", errorMessageOut);
            if (buildPrismaticColumnsPipeline_ == nullptr) {
                return false;
            }
        }
        if (prismaticVisibilityPipeline_ == nullptr) {
            prismaticVisibilityPipeline_ = createCatalogPrismaticVisibilityGraphicsPipeline(
                gpuDevice_, activePrismaticVisibilityVertexBytecode_, activePrismaticVisibilityFragmentBytecode_,
                errorMessageOut);
            if (prismaticVisibilityPipeline_ == nullptr) {
                return false;
            }
        }
        if (prismaticShadowPipeline_ == nullptr) {
            prismaticShadowPipeline_ = createCatalogPrismaticShadowGraphicsPipeline(
                gpuDevice_, activePrismaticShadowVertexBytecode_, activePrismaticDepthOnlyFragmentBytecode_,
                errorMessageOut);
            if (prismaticShadowPipeline_ == nullptr) {
                return false;
            }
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
    SDL_GPUComputePipeline* nextBuildPrismatic = nullptr;
    SDL_GPUGraphicsPipeline* nextShade = nullptr;
    SDL_GPUGraphicsPipeline* nextPrismaticVisibility = nullptr;
    SDL_GPUGraphicsPipeline* nextPrismaticShadow = nullptr;
    auto releasePartial = [&]() noexcept {
        for (SDL_GPUComputePipeline* pipeline :
             {nextBake, nextRaymarch, nextResolve, nextResolveColumns, nextBuildPrismatic}) {
            if (pipeline != nullptr) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, pipeline);
            }
        }
        for (SDL_GPUGraphicsPipeline* pipeline : {nextShade, nextPrismaticVisibility, nextPrismaticShadow}) {
            if (pipeline != nullptr) {
                SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, pipeline);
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
    if (compileOutcome.recompiledBuildPrismaticColumns) {
        nextBuildPrismatic =
            createCatalogComputePipeline(gpuDevice_, compileOutcome.buildPrismaticColumnsBytecode,
                                         buildPrismaticColumnsLayout, "BuildPrismaticColumns", errorMessageOut);
        if (nextBuildPrismatic == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledPrismaticVisibilityVertex || compileOutcome.recompiledPrismaticVisibilityFragment) {
        const auto& vertexBytes = compileOutcome.recompiledPrismaticVisibilityVertex
                                      ? compileOutcome.prismaticVisibilityVertexBytecode
                                      : activePrismaticVisibilityVertexBytecode_;
        const auto& fragmentBytes = compileOutcome.recompiledPrismaticVisibilityFragment
                                        ? compileOutcome.prismaticVisibilityFragmentBytecode
                                        : activePrismaticVisibilityFragmentBytecode_;
        nextPrismaticVisibility =
            createCatalogPrismaticVisibilityGraphicsPipeline(gpuDevice_, vertexBytes, fragmentBytes, errorMessageOut);
        if (nextPrismaticVisibility == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledPrismaticShadowVertex || compileOutcome.recompiledPrismaticDepthOnlyFragment) {
        const auto& vertexBytes = compileOutcome.recompiledPrismaticShadowVertex
                                      ? compileOutcome.prismaticShadowVertexBytecode
                                      : activePrismaticShadowVertexBytecode_;
        const auto& fragmentBytes = compileOutcome.recompiledPrismaticDepthOnlyFragment
                                        ? compileOutcome.prismaticDepthOnlyFragmentBytecode
                                        : activePrismaticDepthOnlyFragmentBytecode_;
        nextPrismaticShadow =
            createCatalogPrismaticShadowGraphicsPipeline(gpuDevice_, vertexBytes, fragmentBytes, errorMessageOut);
        if (nextPrismaticShadow == nullptr) {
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
    const auto replaceCompute = [&](SDL_GPUComputePipeline*& target, SDL_GPUComputePipeline* replacement,
                                    std::vector<std::uint8_t>& activeBytes, const std::vector<std::uint8_t>& newBytes) {
        if (replacement == nullptr) {
            return;
        }
        if (target != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, target);
        }
        target = replacement;
        activeBytes = newBytes;
    };
    replaceCompute(bakeVolumePipeline_, nextBake, activeBakeVolumeBytecode_, compileOutcome.bakeVolumeBytecode);
    replaceCompute(raymarchPipeline_, nextRaymarch, activeRaymarchBytecode_, compileOutcome.raymarchBytecode);
    replaceCompute(resolveLandformPipeline_, nextResolve, activeResolveLandformBytecode_,
                   compileOutcome.resolveLandformBytecode);
    replaceCompute(resolveColumnsPipeline_, nextResolveColumns, activeResolveColumnsBytecode_,
                   compileOutcome.resolveColumnsBytecode);
    replaceCompute(buildPrismaticColumnsPipeline_, nextBuildPrismatic, activeBuildPrismaticColumnsBytecode_,
                   compileOutcome.buildPrismaticColumnsBytecode);
    if (nextBake != nullptr || nextRaymarch != nullptr || nextResolve != nullptr || nextResolveColumns != nullptr) {
        bakedVolumeValid_ = false;
    }
    if (nextBuildPrismatic != nullptr) {
        prismaticColumnsBuilt_ = false;
    }
    if (nextPrismaticVisibility != nullptr) {
        if (prismaticVisibilityPipeline_ != nullptr) {
            SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, prismaticVisibilityPipeline_);
        }
        prismaticVisibilityPipeline_ = nextPrismaticVisibility;
        if (compileOutcome.recompiledPrismaticVisibilityVertex) {
            activePrismaticVisibilityVertexBytecode_ = compileOutcome.prismaticVisibilityVertexBytecode;
        }
        if (compileOutcome.recompiledPrismaticVisibilityFragment) {
            activePrismaticVisibilityFragmentBytecode_ = compileOutcome.prismaticVisibilityFragmentBytecode;
        }
    }
    if (nextPrismaticShadow != nullptr) {
        if (prismaticShadowPipeline_ != nullptr) {
            SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, prismaticShadowPipeline_);
        }
        prismaticShadowPipeline_ = nextPrismaticShadow;
        if (compileOutcome.recompiledPrismaticShadowVertex) {
            activePrismaticShadowVertexBytecode_ = compileOutcome.prismaticShadowVertexBytecode;
        }
        if (compileOutcome.recompiledPrismaticDepthOnlyFragment) {
            activePrismaticDepthOnlyFragmentBytecode_ = compileOutcome.prismaticDepthOnlyFragmentBytecode;
        }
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

} // namespace derivean::catalog
