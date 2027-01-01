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
constexpr CatalogComputePipelineLayout resolveLandformLayout{0U, 0U, 1U, 0U, 1U, 2U};
constexpr CatalogComputePipelineLayout resolveColumnsLayout{2U, 1U, 3U, 0U, 1U, 3U};
constexpr CatalogComputePipelineLayout buildPrismaticColumnsLayout{0U, 0U, 0U, 0U, 3U, 3U};

[[nodiscard]] bool areStratigraphyRecordsEqual(const terrain::sparseSdf::GpuColumnStratigraphyRecord& left,
                                               const terrain::sparseSdf::GpuColumnStratigraphyRecord& right) noexcept {
    if (left.header != right.header) {
        return false;
    }
    const std::uint32_t activeCount = std::min(left.header.x, terrain::sparseSdf::sparseSdfMaximumHorizons);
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
                                                               std::uint32_t viewportWidthPixels,
                                                               std::uint32_t viewportHeightPixels) {
    if (prismaticBuffers_.capacityColumnCount == 0U) {
        if (!terrain::prismaticMeshlets::createPrismaticColumnBufferResources(
                gpuDevice_, terrain::prismaticMeshlets::catalogPrismaticColumnMaximumCapacity, prismaticBuffers_)) {
            return false;
        }
        prismaticStaticIndexUploaded_ = false;
        prismaticColumnsBuilt_ = false;
    }
    if (!prismaticStaticIndexUploaded_) {
        if (!terrain::prismaticMeshlets::uploadStaticPrismaticColumnIndexTable(gpuDevice_, commandBuffer,
                                                                               prismaticBuffers_)) {
            return false;
        }
        pendingPrismaticStaticIndexUpload_ = true;
    }
    return ensureCatalogPrismaticColumnTargets(gpuDevice_, viewportWidthPixels, viewportHeightPixels,
                                               prismaticTargets_);
}

bool CatalogTurntableRenderer::uploadStratigraphyIfNeeded(
    SDL_GPUCommandBuffer* commandBuffer, const terrain::sparseSdf::GpuColumnStratigraphyRecord& stratigraphy) {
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
        bakeVolumePipeline_ = createCatalogComputePipeline(gpuDevice_, "shader/CatalogBakeSpecimenVolume.comp",
                                                           bakeVolumeLayout, "BakeVolume", errorMessageOut);
        if (bakeVolumePipeline_ == nullptr) {
            return false;
        }
    }
    if (volumeMode == volumeModeLandformStack && resolveLandformPipeline_ == nullptr) {
        resolveLandformPipeline_ =
            createCatalogComputePipeline(gpuDevice_, "shader/CatalogTurntableResolveLandform.comp",
                                         resolveLandformLayout, "ResolveLandform", errorMessageOut);
        if (resolveLandformPipeline_ == nullptr) {
            return false;
        }
    }
    if (volumeMode == volumeModePrismaticColumns) {
        if (resolveColumnsPipeline_ == nullptr) {
            resolveColumnsPipeline_ =
                createCatalogComputePipeline(gpuDevice_, "shader/CatalogTurntableResolveColumns.comp",
                                             resolveColumnsLayout, "ResolveColumns", errorMessageOut);
            if (resolveColumnsPipeline_ == nullptr) {
                return false;
            }
        }
        if (buildPrismaticColumnsPipeline_ == nullptr) {
            buildPrismaticColumnsPipeline_ =
                createCatalogComputePipeline(gpuDevice_, "shader/CatalogBuildPrismaticColumns.comp",
                                             buildPrismaticColumnsLayout, "BuildPrismaticColumns", errorMessageOut);
            if (buildPrismaticColumnsPipeline_ == nullptr) {
                return false;
            }
        }
        if (prismaticVisibilityPipeline_ == nullptr) {
            prismaticVisibilityPipeline_ = createCatalogPrismaticVisibilityGraphicsPipeline(
                gpuDevice_, "shader/CatalogPrismaticColumnsVisibility.vert",
                "shader/CatalogPrismaticColumnsVisibility.frag", errorMessageOut);
            if (prismaticVisibilityPipeline_ == nullptr) {
                return false;
            }
        }
        if (prismaticShadowPipeline_ == nullptr) {
            prismaticShadowPipeline_ = createCatalogPrismaticShadowGraphicsPipeline(
                gpuDevice_, "shader/CatalogPrismaticColumnsShadow.vert", "shader/CatalogPrismaticColumnsDepthOnly.frag",
                errorMessageOut);
            if (prismaticShadowPipeline_ == nullptr) {
                return false;
            }
        }
    }
    return true;
}

} // namespace derivean::catalog
