#include "macro-landscape/fn/CatalogMacroLandscapeMath.hpp"
#include "macro-landscape/fn/CatalogMacroLandscapePipelines.hpp"
#include "macro-landscape/service/CatalogMacroLandscapeRenderer.hpp"

#include <cstring>

namespace derivean::catalog {
namespace {

constexpr CatalogMacroComputePipelineSpecification bakeHeightfieldSpecification{0U, 0U, 2U, 0U, 1U, 8U, 8U, 1U};
constexpr CatalogMacroComputePipelineSpecification erodeHeightfieldSpecification{4U, 0U, 3U, 0U, 1U, 16U, 16U, 1U};
constexpr CatalogMacroComputePipelineSpecification bakeOcclusionSpecification{2U, 0U, 1U, 0U, 1U, 8U, 8U, 1U};
constexpr CatalogMacroComputePipelineSpecification subdivideSpecification{2U, 1U, 0U, 3U, 2U, 64U, 1U, 1U};

} // namespace

bool CatalogMacroLandscapeRenderer::ensureDepthTargetCapacity(std::uint32_t targetWidthPixels,
                                                              std::uint32_t targetHeightPixels) {
    if (depthTargetTexture_ != nullptr && depthTargetWidthPixels_ == targetWidthPixels &&
        depthTargetHeightPixels_ == targetHeightPixels) {
        return true;
    }
    if (depthTargetTexture_ != nullptr) {
        SDL_WaitForGPUIdle(gpuDevice_);
        SDL_ReleaseGPUTexture(gpuDevice_, depthTargetTexture_);
        depthTargetTexture_ = nullptr;
    }
    SDL_GPUTextureCreateInfo depthDescription{};
    depthDescription.type = SDL_GPU_TEXTURETYPE_2D;
    depthDescription.format = SDL_GPU_TEXTUREFORMAT_D32_FLOAT;
    depthDescription.usage = SDL_GPU_TEXTUREUSAGE_DEPTH_STENCIL_TARGET;
    depthDescription.width = targetWidthPixels;
    depthDescription.height = targetHeightPixels;
    depthDescription.layer_count_or_depth = 1U;
    depthDescription.num_levels = 1U;
    depthDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;
    depthTargetTexture_ = SDL_CreateGPUTexture(gpuDevice_, &depthDescription);
    if (depthTargetTexture_ == nullptr) {
        return false;
    }
    depthTargetWidthPixels_ = targetWidthPixels;
    depthTargetHeightPixels_ = targetHeightPixels;
    return true;
}

bool CatalogMacroLandscapeRenderer::uploadStaticIndexBufferIfNeeded(SDL_GPUCommandBuffer* commandBuffer) {
    if (patchIndexBufferUploaded_) {
        return true;
    }
    const auto indexTable = buildCatalogMacroPatchIndexTable();
    void* mappedPointer = SDL_MapGPUTransferBuffer(gpuDevice_, patchIndexTransferBuffer_, true);
    if (mappedPointer == nullptr) {
        return false;
    }
    const auto byteCount = static_cast<Uint32>(indexTable.size() * sizeof(std::uint16_t));
    std::memcpy(mappedPointer, indexTable.data(), byteCount);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, patchIndexTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTransferBufferLocation sourceLocation{.transfer_buffer = patchIndexTransferBuffer_, .offset = 0U};
    const SDL_GPUBufferRegion destinationRegion{.buffer = patchIndexBuffer_, .offset = 0U, .size = byteCount};
    SDL_UploadToGPUBuffer(copyPass, &sourceLocation, &destinationRegion, true);
    SDL_EndGPUCopyPass(copyPass);
    pendingPatchIndexUploadCommit_ = true;
    return true;
}

bool CatalogMacroLandscapeRenderer::applyHotReload(const CatalogShaderCompileOutcome& compileOutcome,
                                                   std::string& errorMessageOut) {
    if (!compileOutcome.succeeded || gpuDevice_ == nullptr) {
        errorMessageOut = compileOutcome.diagnosticMessage;
        return false;
    }
    SDL_GPUComputePipeline* nextBakeHeightfield = nullptr;
    SDL_GPUComputePipeline* nextErodeHeightfield = nullptr;
    SDL_GPUComputePipeline* nextBakeOcclusion = nullptr;
    SDL_GPUComputePipeline* nextSubdivide = nullptr;
    SDL_GPUGraphicsPipeline* nextSky = nullptr;
    SDL_GPUGraphicsPipeline* nextLandscape = nullptr;
    const auto releasePartial = [&]() noexcept {
        for (SDL_GPUComputePipeline* pipeline :
             {nextBakeHeightfield, nextErodeHeightfield, nextBakeOcclusion, nextSubdivide}) {
            if (pipeline != nullptr) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, pipeline);
            }
        }
        for (SDL_GPUGraphicsPipeline* pipeline : {nextSky, nextLandscape}) {
            if (pipeline != nullptr) {
                SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, pipeline);
            }
        }
    };

    if (compileOutcome.recompiledMacroBakeHeightfield) {
        nextBakeHeightfield =
            createMacroLandscapeComputePipeline(gpuDevice_, compileOutcome.macroBakeHeightfieldBytecode,
                                                bakeHeightfieldSpecification, "BakeHeightfield", errorMessageOut);
        if (nextBakeHeightfield == nullptr) {
            return false;
        }
    }
    if (compileOutcome.recompiledMacroErodeHeightfield) {
        nextErodeHeightfield =
            createMacroLandscapeComputePipeline(gpuDevice_, compileOutcome.macroErodeHeightfieldBytecode,
                                                erodeHeightfieldSpecification, "ErodeHeightfield", errorMessageOut);
        if (nextErodeHeightfield == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledMacroBakeOcclusion) {
        nextBakeOcclusion =
            createMacroLandscapeComputePipeline(gpuDevice_, compileOutcome.macroBakeOcclusionBytecode,
                                                bakeOcclusionSpecification, "BakeOcclusion", errorMessageOut);
        if (nextBakeOcclusion == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledMacroSubdivideQuadtree) {
        nextSubdivide =
            createMacroLandscapeComputePipeline(gpuDevice_, compileOutcome.macroSubdivideQuadtreeBytecode,
                                                subdivideSpecification, "SubdivideQuadtree", errorMessageOut);
        if (nextSubdivide == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledVertex || compileOutcome.recompiledMacroSkyBackdrop) {
        const auto& vertexBytes =
            compileOutcome.recompiledVertex ? compileOutcome.vertexBytecode : activeFullscreenVertexBytecode_;
        const auto& skyBytes = compileOutcome.recompiledMacroSkyBackdrop ? compileOutcome.macroSkyBackdropBytecode
                                                                         : activeSkyBackdropBytecode_;
        nextSky = createMacroLandscapeGraphicsPipeline(gpuDevice_, colorTargetFormat_, vertexBytes, skyBytes, false, 0U,
                                                       0U, 0U, 0U, 1U, "SkyBackdrop", errorMessageOut);
        if (nextSky == nullptr) {
            releasePartial();
            return false;
        }
    }
    if (compileOutcome.recompiledMacroLandscapeVertex || compileOutcome.recompiledMacroLandscapeFragment) {
        const auto& vertexBytes = compileOutcome.recompiledMacroLandscapeVertex
                                      ? compileOutcome.macroLandscapeVertexBytecode
                                      : activeLandscapeVertexBytecode_;
        const auto& fragmentBytes = compileOutcome.recompiledMacroLandscapeFragment
                                        ? compileOutcome.macroLandscapeFragmentBytecode
                                        : activeLandscapeFragmentBytecode_;
        nextLandscape =
            createMacroLandscapeGraphicsPipeline(gpuDevice_, colorTargetFormat_, vertexBytes, fragmentBytes, true, 1U,
                                                 1U, 1U, 2U, 1U, "TerrainPatches", errorMessageOut);
        if (nextLandscape == nullptr) {
            releasePartial();
            return false;
        }
    }

    SDL_WaitForGPUIdle(gpuDevice_);
    if (nextBakeHeightfield != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, bakeHeightfieldPipeline_);
        bakeHeightfieldPipeline_ = nextBakeHeightfield;
        activeBakeHeightfieldBytecode_ = compileOutcome.macroBakeHeightfieldBytecode;
        macroCachesBaked_ = false;
    }
    if (nextErodeHeightfield != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, erodeHeightfieldPipeline_);
        erodeHeightfieldPipeline_ = nextErodeHeightfield;
        activeErodeHeightfieldBytecode_ = compileOutcome.macroErodeHeightfieldBytecode;
        macroCachesBaked_ = false;
    }
    if (nextBakeOcclusion != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, bakeOcclusionPipeline_);
        bakeOcclusionPipeline_ = nextBakeOcclusion;
        activeBakeOcclusionBytecode_ = compileOutcome.macroBakeOcclusionBytecode;
        macroCachesBaked_ = false;
    }
    if (nextSubdivide != nullptr) {
        SDL_ReleaseGPUComputePipeline(gpuDevice_, subdivideQuadtreePipeline_);
        subdivideQuadtreePipeline_ = nextSubdivide;
        activeSubdivideQuadtreeBytecode_ = compileOutcome.macroSubdivideQuadtreeBytecode;
    }
    if (nextSky != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, skyBackdropPipeline_);
        skyBackdropPipeline_ = nextSky;
        if (compileOutcome.recompiledVertex) {
            activeFullscreenVertexBytecode_ = compileOutcome.vertexBytecode;
        }
        if (compileOutcome.recompiledMacroSkyBackdrop) {
            activeSkyBackdropBytecode_ = compileOutcome.macroSkyBackdropBytecode;
        }
    }
    if (nextLandscape != nullptr) {
        SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, landscapePipeline_);
        landscapePipeline_ = nextLandscape;
        if (compileOutcome.recompiledMacroLandscapeVertex) {
            activeLandscapeVertexBytecode_ = compileOutcome.macroLandscapeVertexBytecode;
        }
        if (compileOutcome.recompiledMacroLandscapeFragment) {
            activeLandscapeFragmentBytecode_ = compileOutcome.macroLandscapeFragmentBytecode;
        }
        macroCachesBaked_ = false;
    }
    ++hotReloadGeneration_;
    invalidateQuadtreeCache();
    return true;
}

} // namespace derivean::catalog
