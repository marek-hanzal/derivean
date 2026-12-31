// Cohesive CatalogTurntableRenderer lifecycle and hybrid frame dispatch (330 lines): owns SDL_GPU pipelines,
// the 192^3 baked specimen volume, hybrid sharp prismatic column meshlet resources, ProceduralPbrTextureCache,
// and the unified deferred PBR/Clay shading pass.

#include "turntable/service/CatalogTurntableRenderer.hpp"

#include "planet-surface/schema/PlanetSurfaceUniforms.hpp"
#include "resource/fn/CatalogResources.hpp"
#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "turntable/fn/CatalogTurntablePipelines.hpp"
#include "turntable/schema/CatalogPrismaticColumnsUniforms.hpp"

#include <cstring>
#include <format>

namespace derivean::catalog {
namespace {

constexpr std::uint32_t specimenVolumeDimension = 192U;
constexpr std::uint32_t specimenVolumeSliceStride = 32U;
constexpr std::uint32_t specimenVolumeSliceGroups = specimenVolumeDimension / specimenVolumeSliceStride;
constexpr std::uint32_t volumeModeLandformStack = 1U;
constexpr std::uint32_t volumeModePrismaticColumns = 2U;
constexpr CatalogComputePipelineLayout raymarchLayout{1U, 0U, 0U, 0U, 1U, 2U};

[[nodiscard]] bool copyEmbeddedShaderBytes(std::string_view shaderKey, std::vector<std::uint8_t>& destinationOut,
                                           std::string& errorMessageOut) {
    const render::EmbeddedResourceView view = findEmbeddedCatalogResource(shaderKey);
    if (view.isEmpty()) {
        errorMessageOut = std::format("Missing embedded catalog shader: {}", shaderKey);
        return false;
    }
    destinationOut.assign(view.dataPointer, view.dataPointer + view.byteCount);
    return true;
}

} // namespace

CatalogTurntableRenderer::~CatalogTurntableRenderer() {
    shutdown();
}

bool CatalogTurntableRenderer::initialize(const render::device::GraphicsDevice& graphicsDevice,
                                          std::string& errorMessageOut) {
    gpuDevice_ = graphicsDevice.deviceHandle();
    linearClampSampler_ = graphicsDevice.linearClampSampler();
    nearestClampSampler_ = graphicsDevice.nearestClampSampler();
    colorTargetFormat_ = graphicsDevice.swapchainFormat();
    if (gpuDevice_ == nullptr || linearClampSampler_ == nullptr || nearestClampSampler_ == nullptr) {
        errorMessageOut = "GraphicsDevice handle or samplers are null.";
        return false;
    }

    if (!copyEmbeddedShaderBytes("shader/CatalogTurntable.vert", activeVertexBytecode_, errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogBakeSpecimenVolume.comp", activeBakeVolumeBytecode_, errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogTurntableRaymarch.comp", activeRaymarchBytecode_, errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogTurntableResolveLandform.comp", activeResolveLandformBytecode_,
                                 errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogTurntableResolveColumns.comp", activeResolveColumnsBytecode_,
                                 errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogTurntableShade.frag", activeShadeBytecode_, errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogBuildPrismaticColumns.comp", activeBuildPrismaticColumnsBytecode_,
                                 errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogPrismaticColumnsVisibility.vert",
                                 activePrismaticVisibilityVertexBytecode_, errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogPrismaticColumnsVisibility.frag",
                                 activePrismaticVisibilityFragmentBytecode_, errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogPrismaticColumnsShadow.vert", activePrismaticShadowVertexBytecode_,
                                 errorMessageOut) ||
        !copyEmbeddedShaderBytes("shader/CatalogPrismaticColumnsDepthOnly.frag",
                                 activePrismaticDepthOnlyFragmentBytecode_, errorMessageOut)) {
        shutdown();
        return false;
    }

    if (!proceduralPbrTextureCache_.initialize(graphicsDevice)) {
        errorMessageOut = "Failed to initialize production ProceduralPbrTextureCache.";
        shutdown();
        return false;
    }

    raymarchPipeline_ =
        createCatalogComputePipeline(gpuDevice_, activeRaymarchBytecode_, raymarchLayout, "Raymarch", errorMessageOut);
    shadePipeline_ = createCatalogShadeGraphicsPipeline(gpuDevice_, colorTargetFormat_, activeVertexBytecode_,
                                                        activeShadeBytecode_, errorMessageOut);
    if (raymarchPipeline_ == nullptr || shadePipeline_ == nullptr) {
        shutdown();
        return false;
    }

    SDL_GPUTextureCreateInfo volumeTextureCreateDescription{};
    volumeTextureCreateDescription.type = SDL_GPU_TEXTURETYPE_3D;
    volumeTextureCreateDescription.format = SDL_GPU_TEXTUREFORMAT_R16_FLOAT;
    volumeTextureCreateDescription.usage = SDL_GPU_TEXTUREUSAGE_SAMPLER | SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE;
    volumeTextureCreateDescription.width = specimenVolumeDimension;
    volumeTextureCreateDescription.height = specimenVolumeDimension;
    volumeTextureCreateDescription.layer_count_or_depth = specimenVolumeDimension;
    volumeTextureCreateDescription.num_levels = 1U;
    volumeTextureCreateDescription.sample_count = SDL_GPU_SAMPLECOUNT_1;
    specimenVolumeTexture_ = SDL_CreateGPUTexture(gpuDevice_, &volumeTextureCreateDescription);

    SDL_GPUBufferCreateInfo stratigraphyBufferCreateDescription{};
    stratigraphyBufferCreateDescription.usage = SDL_GPU_BUFFERUSAGE_COMPUTE_STORAGE_READ;
    stratigraphyBufferCreateDescription.size =
        static_cast<Uint32>(sizeof(render::sparseSdf::GpuColumnStratigraphyRecord));
    stratigraphyBuffer_ = SDL_CreateGPUBuffer(gpuDevice_, &stratigraphyBufferCreateDescription);

    SDL_GPUTransferBufferCreateInfo transferCreateDescription{};
    transferCreateDescription.usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD;
    transferCreateDescription.size = stratigraphyBufferCreateDescription.size;
    stratigraphyTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &transferCreateDescription);

    if (specimenVolumeTexture_ == nullptr || stratigraphyBuffer_ == nullptr || stratigraphyTransferBuffer_ == nullptr) {
        errorMessageOut = std::format("Failed to allocate turntable GPU resources: {}", SDL_GetError());
        shutdown();
        return false;
    }
    return true;
}

void CatalogTurntableRenderer::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    proceduralPbrTextureCache_.release();
    for (SDL_GPUComputePipeline** pipelineSlot : {&bakeVolumePipeline_, &raymarchPipeline_, &resolveLandformPipeline_,
                                                  &resolveColumnsPipeline_, &buildPrismaticColumnsPipeline_}) {
        if (*pipelineSlot != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, *pipelineSlot);
            *pipelineSlot = nullptr;
        }
    }
    for (SDL_GPUGraphicsPipeline** pipelineSlot :
         {&shadePipeline_, &prismaticVisibilityPipeline_, &prismaticShadowPipeline_}) {
        if (*pipelineSlot != nullptr) {
            SDL_ReleaseGPUGraphicsPipeline(gpuDevice_, *pipelineSlot);
            *pipelineSlot = nullptr;
        }
    }
    releaseCatalogPrismaticColumnTargets(gpuDevice_, prismaticTargets_);
    render::prismaticMeshlets::releasePrismaticColumnBufferResources(gpuDevice_, prismaticBuffers_);
    if (specimenVolumeTexture_ != nullptr) {
        SDL_ReleaseGPUTexture(gpuDevice_, specimenVolumeTexture_);
        specimenVolumeTexture_ = nullptr;
    }
    for (SDL_GPUBuffer** bufferSlot : {&geometrySampleBuffer_, &stratigraphyBuffer_}) {
        if (*bufferSlot != nullptr) {
            SDL_ReleaseGPUBuffer(gpuDevice_, *bufferSlot);
            *bufferSlot = nullptr;
        }
    }
    if (stratigraphyTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, stratigraphyTransferBuffer_);
        stratigraphyTransferBuffer_ = nullptr;
    }
    geometrySampleCapacityPixels_ = 0U;
    stratigraphyUploaded_ = false;
    bakedVolumeValid_ = false;
    lastFrameBakedSpecimenVolume_ = false;
    prismaticStaticIndexUploaded_ = false;
    pendingPrismaticStaticIndexUpload_ = false;
    prismaticColumnsBuilt_ = false;
    nearestClampSampler_ = nullptr;
    linearClampSampler_ = nullptr;
    gpuDevice_ = nullptr;
}

void CatalogTurntableRenderer::finishFrameSubmission(bool wasSubmitted) noexcept {
    proceduralPbrTextureCache_.finishSubmission(wasSubmitted);
    if (wasSubmitted && pendingPrismaticStaticIndexUpload_) {
        prismaticStaticIndexUploaded_ = true;
    }
    pendingPrismaticStaticIndexUpload_ = false;
}

bool CatalogTurntableRenderer::bakeSpecimenVolumeIfNeeded(SDL_GPUCommandBuffer* commandBuffer,
                                                          const CatalogTurntableFrameUniforms& frameUniforms,
                                                          const CatalogSpecimenGeologicalUniforms& geologicalUniforms) {
    lastFrameBakedSpecimenVolume_ = false;
    const std::uint32_t kind = frameUniforms.specimenConfiguration.x;
    const std::uint32_t materialKey =
        (frameUniforms.specimenConfiguration.y << 1U) | (frameUniforms.specimenConfiguration.z & 1U);
    const std::uint32_t volumeMode = frameUniforms.specimenConfiguration.w;
    std::string ignoredError;
    if (!ensureVolumeBakeAndResolvePipelines(volumeMode, ignoredError)) {
        return false;
    }
    if (volumeMode == volumeModePrismaticColumns) {
        bakedSpecimenKind_ = kind;
        bakedMaterialOverride_ = materialKey;
        bakedVolumeValid_ = true;
        return true;
    }
    if (bakedVolumeValid_ && bakedSpecimenKind_ == kind && bakedMaterialOverride_ == materialKey) {
        return true;
    }
    SDL_GPUStorageTextureReadWriteBinding volumeBinding{
        .texture = specimenVolumeTexture_, .mip_level = 0U, .layer = 0U, .cycle = true};
    SDL_GPUComputePass* bakePass = SDL_BeginGPUComputePass(commandBuffer, &volumeBinding, 1U, nullptr, 0U);
    if (bakePass == nullptr) {
        return false;
    }
    SDL_BindGPUComputePipeline(bakePass, bakeVolumePipeline_);
    SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    SDL_PushGPUComputeUniformData(commandBuffer, 1U, &geologicalUniforms, sizeof(geologicalUniforms));
    SDL_BindGPUComputeStorageBuffers(bakePass, 0U, &stratigraphyBuffer_, 1U);
    SDL_DispatchGPUCompute(bakePass, specimenVolumeDimension / 8U, specimenVolumeDimension / 8U,
                           specimenVolumeSliceGroups);
    SDL_EndGPUComputePass(bakePass);

    bakedSpecimenKind_ = kind;
    bakedMaterialOverride_ = materialKey;
    bakedVolumeValid_ = true;
    lastFrameBakedSpecimenVolume_ = true;
    return true;
}

bool CatalogTurntableRenderer::recordFrame(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* colorTargetTexture,
                                           const CatalogTurntableFrameUniforms& frameUniforms,
                                           const CatalogSpecimenGeologicalUniforms& geologicalUniforms,
                                           const render::sparseSdf::GpuColumnStratigraphyRecord& stratigraphyRecord,
                                           SDL_Rect turntableViewportRectangle) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || colorTargetTexture == nullptr ||
        raymarchPipeline_ == nullptr || shadePipeline_ == nullptr || turntableViewportRectangle.w <= 0 ||
        turntableViewportRectangle.h <= 0) {
        return false;
    }
    const auto viewportWidth = static_cast<std::uint32_t>(turntableViewportRectangle.w);
    const auto viewportHeight = static_cast<std::uint32_t>(turntableViewportRectangle.h);
    const std::uint32_t volumeMode = frameUniforms.specimenConfiguration.w;
    if (!ensureGeometrySampleBufferCapacity(viewportWidth, viewportHeight) ||
        !uploadStratigraphyIfNeeded(commandBuffer, stratigraphyRecord)) {
        return false;
    }

    const engine::surfaceExplorer::SurfaceExplorer neutralExplorer{};
    render::world::PlanetSurfaceUniforms neutralSurfaceUniforms{};
    neutralSurfaceUniforms.surfaceWeatheringAndValleyHazeParameters = {0.0f, 0.0f, 0.0f, 0.0f};
    if (!proceduralPbrTextureCache_.prepareFrame(commandBuffer, neutralExplorer, 6'371'000.0, nullptr,
                                                 neutralSurfaceUniforms, false) ||
        !bakeSpecimenVolumeIfNeeded(commandBuffer, frameUniforms, geologicalUniforms)) {
        return false;
    }

    // Pass 2+3: Hybrid Sharp Prismatic Meshlet Raster+Shadow+Resolve (zero 3D SDF raymarch on sharp columns -> 120+ FPS
    // even at 2880x1800 Retina close-up) OR standard 192^3 Volume Raymarch + Landform Analytical Resolve.
    if (volumeMode == volumeModePrismaticColumns) {
        if (!ensurePrismaticMeshletResources(commandBuffer, viewportWidth, viewportHeight)) {
            return false;
        }
        const CatalogPrismaticColumnsUniforms prismaticUniforms = buildCatalogPrismaticColumnsUniforms(
            frameUniforms, geologicalUniforms, prismaticBuffers_.capacityColumnCount);
        const std::uint32_t materialKey =
            (frameUniforms.specimenConfiguration.y << 1U) | (frameUniforms.specimenConfiguration.z & 1U);
        if (!prismaticColumnsBuilt_ || builtPrismaticMaterialKey_ != materialKey) {
            if (!recordCatalogPrismaticColumnBuildPass(gpuDevice_, commandBuffer, buildPrismaticColumnsPipeline_,
                                                       prismaticBuffers_, frameUniforms, geologicalUniforms,
                                                       prismaticUniforms)) {
                return false;
            }
            prismaticColumnsBuilt_ = true;
            builtPrismaticMaterialKey_ = materialKey;
        }
        if (!recordCatalogPrismaticColumnRasterAndResolvePasses(
                commandBuffer, nearestClampSampler_, prismaticShadowPipeline_, prismaticVisibilityPipeline_,
                resolveColumnsPipeline_, prismaticBuffers_, prismaticTargets_, geometrySampleBuffer_, frameUniforms,
                geologicalUniforms, prismaticUniforms, viewportWidth, viewportHeight)) {
            return false;
        }
    } else {
        SDL_GPUStorageBufferReadWriteBinding outputBinding{.buffer = geometrySampleBuffer_, .cycle = true};
        SDL_GPUComputePass* raymarchPass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &outputBinding, 1U);
        if (raymarchPass == nullptr) {
            return false;
        }
        SDL_GPUTextureSamplerBinding volumeSampler{.texture = specimenVolumeTexture_, .sampler = linearClampSampler_};
        SDL_BindGPUComputePipeline(raymarchPass, raymarchPipeline_);
        SDL_BindGPUComputeSamplers(raymarchPass, 0U, &volumeSampler, 1U);
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
        SDL_PushGPUComputeUniformData(commandBuffer, 1U, &geologicalUniforms, sizeof(geologicalUniforms));
        SDL_DispatchGPUCompute(raymarchPass, (viewportWidth + 7U) / 8U, (viewportHeight + 7U) / 8U, 1U);
        SDL_EndGPUComputePass(raymarchPass);

        if (volumeMode == volumeModeLandformStack) {
            SDL_GPUStorageBufferReadWriteBinding resolveBinding{.buffer = geometrySampleBuffer_, .cycle = false};
            SDL_GPUComputePass* resolvePass = SDL_BeginGPUComputePass(commandBuffer, nullptr, 0U, &resolveBinding, 1U);
            if (resolvePass == nullptr) {
                return false;
            }
            SDL_BindGPUComputePipeline(resolvePass, resolveLandformPipeline_);
            SDL_BindGPUComputeStorageBuffers(resolvePass, 0U, &stratigraphyBuffer_, 1U);
            SDL_PushGPUComputeUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
            SDL_PushGPUComputeUniformData(commandBuffer, 1U, &geologicalUniforms, sizeof(geologicalUniforms));
            SDL_DispatchGPUCompute(resolvePass, (viewportWidth + 7U) / 8U, (viewportHeight + 7U) / 8U, 1U);
            SDL_EndGPUComputePass(resolvePass);
        }
    }

    // Pass 4: ONE Unified Deferred Shading Pass (PBR Cache + Dielectric Shading + Clay Mode + AgX).
    SDL_GPUColorTargetInfo colorTarget{};
    colorTarget.texture = colorTargetTexture;
    colorTarget.clear_color = {0.043f, 0.067f, 0.090f, 1.0f};
    colorTarget.load_op = SDL_GPU_LOADOP_CLEAR;
    colorTarget.store_op = SDL_GPU_STOREOP_STORE;
    SDL_GPURenderPass* renderPass = SDL_BeginGPURenderPass(commandBuffer, &colorTarget, 1U, nullptr);
    if (renderPass == nullptr) {
        return false;
    }
    const SDL_GPUViewport viewport{static_cast<float>(turntableViewportRectangle.x),
                                   static_cast<float>(turntableViewportRectangle.y),
                                   static_cast<float>(turntableViewportRectangle.w),
                                   static_cast<float>(turntableViewportRectangle.h),
                                   0.0f,
                                   1.0f};
    SDL_SetGPUViewport(renderPass, &viewport);
    SDL_SetGPUScissor(renderPass, &turntableViewportRectangle);
    SDL_BindGPUGraphicsPipeline(renderPass, shadePipeline_);
    proceduralPbrTextureCache_.bindFragmentSamplers(renderPass, 0U);
    SDL_BindGPUFragmentStorageBuffers(renderPass, 0U, &geometrySampleBuffer_, 1U);
    SDL_PushGPUFragmentUniformData(commandBuffer, 0U, &frameUniforms, sizeof(frameUniforms));
    const render::proceduralPbrCache::ProceduralPbrCacheUniforms& proceduralPbrUniforms =
        proceduralPbrTextureCache_.cacheUniforms();
    SDL_PushGPUFragmentUniformData(commandBuffer, 1U, &proceduralPbrUniforms, sizeof(proceduralPbrUniforms));
    SDL_DrawGPUPrimitives(renderPass, 3U, 1U, 0U, 0U);
    SDL_EndGPURenderPass(renderPass);
    return true;
}

} // namespace derivean::catalog
