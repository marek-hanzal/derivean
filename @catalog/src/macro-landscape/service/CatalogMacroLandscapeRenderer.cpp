// Cohesive CatalogMacroLandscapeRenderer GPU resource ownership, shared @render MesoSurfaceEvolutionPipeline bake
// handoff, zero-hole adaptive quadtree subdivision with stationary-camera dirty caching, and single-command Reverse-Z
// indirect terrain + standing-water rasterization (420 lines).
#include "macro-landscape/service/CatalogMacroLandscapeRenderer.hpp"

#include "macro-landscape/fn/CatalogMacroLandscapeMath.hpp"
#include "macro-landscape/fn/CatalogMacroLandscapePipelines.hpp"
#include "meso-evolution/constant/MesoEvolutionRecipePresets.hpp"
#include "meso-evolution/fn/MesoEvolutionPipelineHelpers.hpp"

#include <algorithm>
#include <array>
#include <cstring>
#include <format>

namespace derivean::catalog {
namespace {

constexpr CatalogMacroComputePipelineSpecification bakeHeightfieldSpecification{0U, 0U, 2U, 0U, 1U, 8U, 8U, 1U};
constexpr CatalogMacroComputePipelineSpecification bakeOcclusionSpecification{2U, 0U, 1U, 0U, 1U, 8U, 8U, 1U};
constexpr CatalogMacroComputePipelineSpecification subdivideSpecification{2U, 1U, 0U, 3U, 2U, 64U, 1U, 1U};

constexpr std::uint32_t catalogExternalAnalyticalSeedRegimeCount = 4U;

} // namespace

CatalogMacroLandscapeRenderer::~CatalogMacroLandscapeRenderer() {
    shutdown();
}

bool CatalogMacroLandscapeRenderer::initialize(const render::device::GraphicsDevice& graphicsDevice,
                                               std::string& errorMessageOut) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    colorTargetFormat_ = graphicsDevice.swapchainFormat();
    if (gpuDevice_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        errorMessageOut = "GraphicsDevice handle or samplers are null for macro landscape renderer.";
        return false;
    }

    if (!evolutionPipeline_.initialize(gpuDevice_, errorMessageOut)) {
        shutdown();
        return false;
    }

    bakeHeightfieldPipeline_ =
        createMacroLandscapeComputePipeline(gpuDevice_, "shader/CatalogMacroBakeHeightfield.comp",
                                            bakeHeightfieldSpecification, "BakeHeightfield", errorMessageOut);
    bakeOcclusionPipeline_ =
        createMacroLandscapeComputePipeline(gpuDevice_, "shader/CatalogMacroBakeOcclusion.comp",
                                            bakeOcclusionSpecification, "BakeOcclusion", errorMessageOut);
    subdivideQuadtreePipeline_ =
        createMacroLandscapeComputePipeline(gpuDevice_, "shader/CatalogMacroSubdivideQuadtree.comp",
                                            subdivideSpecification, "SubdivideQuadtree", errorMessageOut);
    skyBackdropPipeline_ = createMacroLandscapeGraphicsPipeline(
        gpuDevice_, colorTargetFormat_, "shader/CatalogTurntable.vert", "shader/CatalogMacroSkyBackdrop.frag", false,
        false, false, false, SDL_GPU_COMPAREOP_GREATER, 0U, 0U, 0U, 0U, 1U, "SkyBackdrop", errorMessageOut);
    landscapePipeline_ = createMacroLandscapeGraphicsPipeline(
        gpuDevice_, colorTargetFormat_, "shader/CatalogMacroLandscape.vert", "shader/CatalogMacroLandscape.frag", true,
        true, true, false, SDL_GPU_COMPAREOP_GREATER, 1U, 1U, 1U, 3U, 1U, "TerrainPatches", errorMessageOut);
    waterSurfacePipeline_ = createMacroLandscapeGraphicsPipeline(
        gpuDevice_, colorTargetFormat_, "shader/CatalogMacroWaterSurface.vert", "shader/CatalogMacroWaterSurface.frag",
        true, false, true, true, SDL_GPU_COMPAREOP_GREATER_OR_EQUAL, 1U, 1U, 1U, 2U, 1U, "WaterSurface",
        errorMessageOut);
    if (bakeHeightfieldPipeline_ == nullptr || bakeOcclusionPipeline_ == nullptr ||
        subdivideQuadtreePipeline_ == nullptr || skyBackdropPipeline_ == nullptr || landscapePipeline_ == nullptr ||
        waterSurfacePipeline_ == nullptr) {
        shutdown();
        return false;
    }

    seedElevationTexture_ = terrain::meso_evolution::createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, catalogMacroHeightfieldDimension);
    seedMasksTexture_ = terrain::meso_evolution::createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, catalogMacroHeightfieldDimension);
    normalOcclusionTexture_ = terrain::meso_evolution::createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, catalogMacroHeightfieldDimension);

    const auto createGpuBuffer = [&](SDL_GPUBufferUsageFlags usage, std::uint32_t byteSize) -> SDL_GPUBuffer* {
        const SDL_GPUBufferCreateInfo description{usage, byteSize, 0U};
        return SDL_CreateGPUBuffer(gpuDevice_, &description);
    };
    constexpr std::uint32_t indexBytes =
        catalogMacroPatchTotalIndexCount * static_cast<std::uint32_t>(sizeof(std::uint16_t));
    constexpr std::uint32_t queueBytes = catalogMacroMaximumQueueNodes * 16U;
    constexpr std::uint32_t leafBytes = catalogMacroMaximumLeafPatches * 16U;
    constexpr std::uint32_t counterBytes = 64U;

    patchIndexBuffer_ = createGpuBuffer(SDL_GPU_BUFFERUSAGE_INDEX, indexBytes);
    quadtreeQueueBufferA_ = createGpuBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, queueBytes);
    quadtreeQueueBufferB_ = createGpuBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ | SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE, queueBytes);
    leafPatchBuffer_ = createGpuBuffer(
        SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_GRAPHICS_STORAGE_READ, leafBytes);
    quadtreeCountersBuffer_ =
        createGpuBuffer(SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_WRITE | SDL_GPU_BUFFERUSAGE_INDIRECT, counterBytes);

    const SDL_GPUTransferBufferCreateInfo indexTransferDescription{SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD, indexBytes, 0U};
    patchIndexTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &indexTransferDescription);

    if (seedElevationTexture_ == nullptr || seedMasksTexture_ == nullptr || normalOcclusionTexture_ == nullptr ||
        patchIndexBuffer_ == nullptr || quadtreeQueueBufferA_ == nullptr || quadtreeQueueBufferB_ == nullptr ||
        leafPatchBuffer_ == nullptr || quadtreeCountersBuffer_ == nullptr || patchIndexTransferBuffer_ == nullptr) {
        errorMessageOut = std::format("Failed to allocate macro landscape GPU resources: {}", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void CatalogMacroLandscapeRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    evolutionPipeline_.shutdown();
    for (SDL_GPUComputePipeline** slot :
         {&bakeHeightfieldPipeline_, &bakeOcclusionPipeline_, &subdivideQuadtreePipeline_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    for (SDL_GPUGraphicsPipeline** slot : {&skyBackdropPipeline_, &landscapePipeline_, &waterSurfacePipeline_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    for (SDL_GPUTexture** slot :
         {&seedElevationTexture_, &seedMasksTexture_, &normalOcclusionTexture_, &depthTargetTexture_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    for (SDL_GPUBuffer** slot : {&patchIndexBuffer_, &quadtreeQueueBufferA_, &quadtreeQueueBufferB_, &leafPatchBuffer_,
                                 &quadtreeCountersBuffer_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    if (patchIndexTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, patchIndexTransferBuffer_);
        patchIndexTransferBuffer_ = nullptr;
    }
    depthTargetWidthPixels_ = 0U;
    depthTargetHeightPixels_ = 0U;
    patchIndexBufferUploaded_ = false;
    macroCachesBaked_ = false;
    lastFrameBakedMacroCache_ = false;
    lastFrameUpdatedQuadtree_ = false;
    quadtreeCacheValid_ = false;
    pendingPatchIndexUploadCommit_ = false;
    pendingMacroCacheBakeCommit_ = false;
    pendingQuadtreeCacheCommit_ = false;
    bakedMacroHasWaterSurface_ = false;
    pendingBakedMacroHasWaterSurface_ = false;
    bakedMacroWaterCeilingMeters_ = 0.0f;
    pendingBakedMacroWaterCeilingMeters_ = 0.0f;
    bakedMacroReliefRegimeIndex_ = 0xFFFFFFFFU;
    pendingBakedMacroReliefRegimeIndex_ = 0xFFFFFFFFU;
    elevationCacheRevision_ = 0U;
    cachedQuadtreeSignature_ = {};
    pendingQuadtreeSignature_ = {};
    gpuDevice_ = nullptr;
}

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

void CatalogMacroLandscapeRenderer::finishFrameSubmission(bool wasSubmitted) noexcept {
    if (wasSubmitted) {
        if (pendingPatchIndexUploadCommit_) {
            patchIndexBufferUploaded_ = true;
        }
        if (pendingMacroCacheBakeCommit_) {
            macroCachesBaked_ = true;
            bakedMacroReliefRegimeIndex_ = pendingBakedMacroReliefRegimeIndex_;
            bakedMacroHasWaterSurface_ = pendingBakedMacroHasWaterSurface_;
            bakedMacroWaterCeilingMeters_ = pendingBakedMacroWaterCeilingMeters_;
            ++elevationCacheRevision_;
        }
        if (pendingQuadtreeCacheCommit_) {
            cachedQuadtreeSignature_ = pendingQuadtreeSignature_;
            quadtreeCacheValid_ = true;
        }
    }
    pendingPatchIndexUploadCommit_ = false;
    pendingMacroCacheBakeCommit_ = false;
    pendingQuadtreeCacheCommit_ = false;
}

void CatalogMacroLandscapeRenderer::invalidateQuadtreeCache() noexcept {
    quadtreeCacheValid_ = false;
    pendingQuadtreeCacheCommit_ = false;
}

bool CatalogMacroLandscapeRenderer::bakeMacroCachesIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                                            const CatalogMacroLandscapeUniforms& macroUniforms) {
    lastFrameBakedMacroCache_ = false;
    const std::uint32_t requestedRegimeIndex = macroUniforms.shadingAndBudgetFlags.w;
    if (macroCachesBaked_ && bakedMacroReliefRegimeIndex_ == requestedRegimeIndex) {
        return true;
    }

    const bool usesExternalAnalyticalSeed = (requestedRegimeIndex < catalogExternalAnalyticalSeedRegimeCount);
    if (usesExternalAnalyticalSeed) {
        std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> bakeTargets{{
            {.texture = seedElevationTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = seedMasksTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
        }};
        SDL_GPUComputePass* heightfieldPass =
            SDL_BeginGPUComputePass(commandBuffer, bakeTargets.data(), 2U, nullptr, 0U);
        if (heightfieldPass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(heightfieldPass, bakeHeightfieldPipeline_);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &macroUniforms, sizeof(macroUniforms));
        SDL_DispatchGPUCompute(heightfieldPass, catalogMacroHeightfieldDimension / 8U,
                               catalogMacroHeightfieldDimension / 8U, 1U);
        SDL_EndGPUComputePass(heightfieldPass);
    }

    const terrain::meso_evolution::MesoEvolutionRecipe recipe =
        terrain::meso_evolution::resolveMesoEvolutionRecipePreset(requestedRegimeIndex);
    if (!evolutionPipeline_.recordEvolutionBake(commandBuffer, recipe,
                                                usesExternalAnalyticalSeed ? seedElevationTexture_ : nullptr,
                                                usesExternalAnalyticalSeed ? seedMasksTexture_ : nullptr)) {
        return false;
    }

    const terrain::meso_evolution::MesoEvolutionOutputs evolutionOutputs = evolutionPipeline_.outputs();
    SDL_GPUStorageTextureReadWriteBinding normalOcclusionBinding{
        .texture = normalOcclusionTexture_, .mip_level = 0U, .layer = 0U, .cycle = true};
    SDL_GPUComputePass* occlusionPass =
        SDL_BeginGPUComputePass(commandBuffer, &normalOcclusionBinding, 1U, nullptr, 0U);
    if (occlusionPass == nullptr) {
        return false;
    }
    std::array<SDL_GPUTextureSamplerBinding, 2U> bakeSamplers{{
        {.texture = evolutionOutputs.elevationMetersTexture, .sampler = nearestClampSampler_},
        {.texture = evolutionOutputs.legacyMacroMasksTexture, .sampler = nearestClampSampler_},
    }};
    SDL_BindGPUComputePipeline(occlusionPass, bakeOcclusionPipeline_);
    SDL_BindGPUComputeSamplers(occlusionPass, 0U, bakeSamplers.data(), 2U);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &macroUniforms, sizeof(macroUniforms));
    SDL_DispatchGPUCompute(occlusionPass, catalogMacroHeightfieldDimension / 8U, catalogMacroHeightfieldDimension / 8U,
                           1U);
    SDL_EndGPUComputePass(occlusionPass);

    pendingMacroCacheBakeCommit_ = true;
    pendingBakedMacroReliefRegimeIndex_ = requestedRegimeIndex;
    pendingBakedMacroHasWaterSurface_ = (recipe.standingWaterDatumMeters > 0.5F);
    pendingBakedMacroWaterCeilingMeters_ =
        pendingBakedMacroHasWaterSurface_
            ? (recipe.standingWaterDatumMeters + std::max(recipe.channelWaterGradeSlope, 0.0F) * 8000.0F)
            : 0.0f;
    quadtreeCacheValid_ = false;
    lastFrameBakedMacroCache_ = true;
    return true;
}

bool CatalogMacroLandscapeRenderer::recordAdaptiveQuadtreePasses(SDL_GPUCommandBuffer* commandBuffer,
                                                                 const CatalogMacroLandscapeUniforms& macroUniforms) {
    const std::uint64_t activeElevationCacheRevision =
        pendingMacroCacheBakeCommit_ ? (elevationCacheRevision_ + 1U) : elevationCacheRevision_;
    const CatalogMacroQuadtreeSignature currentSignature =
        buildCatalogMacroQuadtreeSignature(macroUniforms, activeElevationCacheRevision);
    if (!pendingMacroCacheBakeCommit_ && quadtreeCacheValid_ && cachedQuadtreeSignature_ == currentSignature) {
        lastFrameUpdatedQuadtree_ = false;
        pendingQuadtreeCacheCommit_ = false;
        return true;
    }

    const terrain::meso_evolution::MesoEvolutionOutputs evolutionOutputs = evolutionPipeline_.outputs();
    std::array<SDL_GPUTextureSamplerBinding, 2U> subdivideSamplers{{
        {.texture = evolutionOutputs.elevationMetersTexture, .sampler = nearestClampSampler_},
        {.texture = evolutionOutputs.legacyMacroMasksTexture, .sampler = linearClampSampler_},
    }};

    {
        std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
            {.buffer = quadtreeQueueBufferA_, .cycle = true},
            {.buffer = leafPatchBuffer_, .cycle = true},
            {.buffer = quadtreeCountersBuffer_, .cycle = true},
        }};
        SDL_GPUComputePass* seedPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 3U);
        if (seedPass == nullptr) {
            return false;
        }
        const CatalogMacroSubdivideUniforms seedUniforms{{0U, 0U, catalogMacroMaximumSubdivideLevel, 0U}};
        SDL_BindGPUComputePipeline(seedPass, subdivideQuadtreePipeline_);
        SDL_BindGPUComputeSamplers(seedPass, 0U, subdivideSamplers.data(), 2U);
        SDL_BindGPUComputeStorageBuffers(seedPass, 0U, &quadtreeQueueBufferB_, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &macroUniforms, sizeof(macroUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &seedUniforms, sizeof(seedUniforms));
        SDL_DispatchGPUCompute(seedPass, catalogMacroSubdivideWorkgroupCounts[0U], 1U, 1U);
        SDL_EndGPUComputePass(seedPass);
    }

    for (std::uint32_t level = 0U; level <= catalogMacroMaximumSubdivideLevel; ++level) {
        const bool evenLevel = (level & 1U) == 0U;
        SDL_GPUBuffer* inputQueue = evenLevel ? quadtreeQueueBufferA_ : quadtreeQueueBufferB_;
        SDL_GPUBuffer* outputQueue = evenLevel ? quadtreeQueueBufferB_ : quadtreeQueueBufferA_;
        std::array<SDL_GPUStorageBufferReadWriteBinding, 3U> writeBindings{{
            {.buffer = outputQueue, .cycle = false},
            {.buffer = leafPatchBuffer_, .cycle = false},
            {.buffer = quadtreeCountersBuffer_, .cycle = false},
        }};
        SDL_GPUComputePass* subdividePass =
            SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, writeBindings.data(), 3U);
        if (subdividePass == nullptr) {
            return false;
        }
        const CatalogMacroSubdivideUniforms levelUniforms{{1U, level, catalogMacroMaximumSubdivideLevel, 0U}};
        SDL_BindGPUComputePipeline(subdividePass, subdivideQuadtreePipeline_);
        SDL_BindGPUComputeSamplers(subdividePass, 0U, subdivideSamplers.data(), 2U);
        SDL_BindGPUComputeStorageBuffers(subdividePass, 0U, &inputQueue, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &macroUniforms, sizeof(macroUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &levelUniforms, sizeof(levelUniforms));
        SDL_DispatchGPUCompute(subdividePass, catalogMacroSubdivideWorkgroupCounts[level], 1U, 1U);
        SDL_EndGPUComputePass(subdividePass);
    }
    pendingQuadtreeSignature_ = currentSignature;
    pendingQuadtreeCacheCommit_ = true;
    lastFrameUpdatedQuadtree_ = true;
    return true;
}

bool CatalogMacroLandscapeRenderer::recordFrame(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture,
                                                std::uint32_t targetWidthPixels, std::uint32_t targetHeightPixels,
                                                const CatalogMacroLandscapeUniforms& macroUniforms,
                                                SDL_Rect viewportRectangle) {
    lastFrameBakedMacroCache_ = false;
    lastFrameUpdatedQuadtree_ = false;
    pendingPatchIndexUploadCommit_ = false;
    pendingMacroCacheBakeCommit_ = false;
    pendingQuadtreeCacheCommit_ = false;
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || colorTargetTexture == nullptr ||
        landscapePipeline_ == nullptr || skyBackdropPipeline_ == nullptr || waterSurfacePipeline_ == nullptr ||
        viewportRectangle.w <= 0 || viewportRectangle.h <= 0) {
        return false;
    }
    if (!ensureDepthTargetCapacity(targetWidthPixels, targetHeightPixels) ||
        !uploadStaticIndexBufferIfNeeded(commandBuffer) || !bakeMacroCachesIfNeeded(commandBuffer, macroUniforms)) {
        return false;
    }
    const bool activeHasWaterSurface =
        pendingMacroCacheBakeCommit_ ? pendingBakedMacroHasWaterSurface_ : bakedMacroHasWaterSurface_;
    const float activeWaterCeilingMeters =
        pendingMacroCacheBakeCommit_ ? pendingBakedMacroWaterCeilingMeters_ : bakedMacroWaterCeilingMeters_;
    CatalogMacroLandscapeUniforms effectiveUniforms = macroUniforms;
    effectiveUniforms.reservedParameters.x = activeWaterCeilingMeters;
    if (!recordAdaptiveQuadtreePasses(commandBuffer, effectiveUniforms)) {
        return false;
    }

    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.043f, 0.067f, 0.090f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;

    SDL_GPUDepthStencilTargetInfo depthTarget{};
    depthTarget.texture = depthTargetTexture_;
    depthTarget.clear_depth = 0.0f;
    depthTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    depthTarget.store_op = SDL_GPU_STOREOP_DONT_CARE;
    depthTarget.stencil_load_op = SDL_GPU_LOADOP_DONT_CARE;
    depthTarget.stencil_store_op = SDL_GPU_STOREOP_DONT_CARE;

    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, &depthTarget);
    if (renderPass == nullptr) {
        return false;
    }
    const SDL_GPUViewport viewport{
        static_cast<float>(viewportRectangle.x),
        static_cast<float>(viewportRectangle.y),
        static_cast<float>(viewportRectangle.w),
        static_cast<float>(viewportRectangle.h),
        0.0f,
        1.0f,
    };
    SDL_SetGPUViewport(renderPass, &viewport);
    SDL_SetGPUScissor(renderPass, &viewportRectangle);

    SDL_BindGPUGraphicsPipeline(renderPass, skyBackdropPipeline_);
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &effectiveUniforms, sizeof(effectiveUniforms));
    SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);

    const terrain::meso_evolution::MesoEvolutionOutputs evolutionOutputs = evolutionPipeline_.outputs();
    SDL_BindGPUGraphicsPipeline(renderPass, landscapePipeline_);
    std::array<SDL_GPUTextureSamplerBinding, 3U> terrainSamplers{{
        {.texture = evolutionOutputs.elevationMetersTexture, .sampler = nearestClampSampler_},
        {.texture = normalOcclusionTexture_, .sampler = linearClampSampler_},
        {.texture = evolutionOutputs.secondaryPhysicalMasksTexture, .sampler = linearClampSampler_},
    }};
    SDL_BindGPUVertexSamplers(renderPass, 0U, terrainSamplers.data(), 1U);
    SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &leafPatchBuffer_, 1U);
    SDL_PushGPUVertexUniformData(commandBuffer, 0U, &effectiveUniforms, sizeof(effectiveUniforms));
    SDL_BindGPUFragmentSamplers(renderPass, 0U, terrainSamplers.data(), 3U);
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &effectiveUniforms, sizeof(effectiveUniforms));
    const SDL_GPUBufferBinding indexBinding{.buffer = patchIndexBuffer_, .offset = 0U};
    SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
    SDL_DrawGPUIndexedPrimitivesIndirect(renderPass, quadtreeCountersBuffer_, 0U, 1U);

    if (activeHasWaterSurface) {
        SDL_BindGPUGraphicsPipeline(renderPass, waterSurfacePipeline_);
        const SDL_GPUTextureSamplerBinding waterVertexSampler{.texture = evolutionOutputs.waterSurfaceElevationTexture,
                                                              .sampler = nearestClampSampler_};
        std::array<SDL_GPUTextureSamplerBinding, 2U> waterFragmentSamplers{{
            {.texture = evolutionOutputs.elevationMetersTexture, .sampler = nearestClampSampler_},
            {.texture = normalOcclusionTexture_, .sampler = linearClampSampler_},
        }};
        SDL_BindGPUVertexSamplers(renderPass, 0U, &waterVertexSampler, 1U);
        SDL_BindGPUVertexStorageBuffers(renderPass, 0U, &leafPatchBuffer_, 1U);
        SDL_PushGPUVertexUniformData(commandBuffer, 0U, &effectiveUniforms, sizeof(effectiveUniforms));
        SDL_BindGPUFragmentSamplers(renderPass, 0U, waterFragmentSamplers.data(), 2U);
        SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &effectiveUniforms, sizeof(effectiveUniforms));
        SDL_BindGPUIndexBuffer(renderPass, &indexBinding, SDL_GPU_INDEXELEMENTSIZE_16BIT);
        SDL_DrawGPUIndexedPrimitivesIndirect(renderPass, quadtreeCountersBuffer_, 0U, 1U);
    }
    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::catalog
