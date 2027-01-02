// Cohesive RAII lifecycle & top-level operator scheduling (660 lines) for MesoSurfaceEvolutionPipeline; owns all GPU
// compute pipelines, lazily allocated & idle-releasable ping-pong scratch textures, 3x 128x128 RGBA8_UNORM per-cell
// operator-space weight maps (0.375 MiB total), and conditional zero-work dispatch ordering for Operators 1..11.
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/fn/MesoEvolutionPipelineHelpers.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"

#include <array>
#include <cstring>
#include <format>

namespace derivean::terrain::meso_evolution {
namespace {

constexpr std::uint32_t mesoDummyTextureDimension = 16U;

[[nodiscard]] SDL_GPUTexture* createMesoEvolutionDummyTexture(SDL_GPUDevice* gpuDevice, SDL_GPUTextureFormat format,
                                                              std::uint32_t dimension,
                                                              SDL_GPUTextureUsageFlags usageFlags) noexcept {
    SDL_GPUTextureCreateInfo description{};
    description.type = SDL_GPU_TEXTURETYPE_2D;
    description.format = format;
    description.usage = usageFlags;
    description.width = dimension;
    description.height = dimension;
    description.layer_count_or_depth = 1U;
    description.num_levels = 1U;
    description.sample_count = SDL_GPU_SAMPLECOUNT_1;
    return SDL_CreateGPUTexture(gpuDevice, &description);
}

[[nodiscard]] bool initializeZeroedSampledDummyTextures(SDL_GPUDevice* gpuDevice, SDL_GPUTexture* rgba8Texture,
                                                        SDL_GPUTexture* rgba16fTexture,
                                                        std::uint32_t dimension) noexcept {
    const std::uint32_t rgba8ByteSize = dimension * dimension * 4U;
    const std::uint32_t rgba16fByteSize = dimension * dimension * 8U;
    const std::size_t totalStagingBytes =
        static_cast<std::size_t>(rgba8ByteSize) + static_cast<std::size_t>(rgba16fByteSize);
    const SDL_GPUTransferBufferCreateInfo transferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = static_cast<std::uint32_t>(totalStagingBytes),
        .props = 0U,
    };
    SDL_GPUTransferBuffer* stagingBuffer = SDL_CreateGPUTransferBuffer(gpuDevice, &transferDescription);
    if (stagingBuffer == nullptr) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, false);
    if (mappedMemory == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    std::memset(mappedMemory, 0, totalStagingBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);

    SDL_GPUCommandBuffer* uploadCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (uploadCommandBuffer == nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(uploadCommandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(uploadCommandBuffer);
        SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
        return false;
    }
    const SDL_GPUTextureTransferInfo rgba8Source{stagingBuffer, 0U, dimension, dimension};
    const SDL_GPUTextureRegion rgba8Destination{rgba8Texture, 0U, 0U, 0U, 0U, 0U, dimension, dimension, 1U};
    SDL_UploadToGPUTexture(copyPass, &rgba8Source, &rgba8Destination, false);

    const SDL_GPUTextureTransferInfo rgba16fSource{stagingBuffer, rgba8ByteSize, dimension, dimension};
    const SDL_GPUTextureRegion rgba16fDestination{rgba16fTexture, 0U, 0U, 0U, 0U, 0U, dimension, dimension, 1U};
    SDL_UploadToGPUTexture(copyPass, &rgba16fSource, &rgba16fDestination, false);

    SDL_EndGPUCopyPass(copyPass);
    const bool submitted = SDL_SubmitGPUCommandBuffer(uploadCommandBuffer);
    SDL_ReleaseGPUTransferBuffer(gpuDevice, stagingBuffer);
    return submitted;
}

[[nodiscard]] bool initializeUnitOperatorWeightTextures(SDL_GPUDevice* gpuDevice, SDL_GPUTransferBuffer* stagingBuffer,
                                                        SDL_GPUTexture* weightsATexture,
                                                        SDL_GPUTexture* weightsBTexture,
                                                        SDL_GPUTexture* weightsCTexture) noexcept {
    void* mappedMemory = SDL_MapGPUTransferBuffer(gpuDevice, stagingBuffer, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    std::memset(mappedMemory, 0xFF, liveMesoOperatorWeightsTotalUploadBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice, stagingBuffer);

    SDL_GPUCommandBuffer* uploadCommandBuffer = SDL_AcquireGPUCommandBuffer(gpuDevice);
    if (uploadCommandBuffer == nullptr) {
        return false;
    }
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(uploadCommandBuffer);
    if (copyPass == nullptr) {
        SDL_CancelGPUCommandBuffer(uploadCommandBuffer);
        return false;
    }
    const std::array<SDL_GPUTexture*, 3U> targets{weightsATexture, weightsBTexture, weightsCTexture};
    for (std::uint32_t layerIndex = 0U; layerIndex < 3U; ++layerIndex) {
        const SDL_GPUTextureTransferInfo source{
            stagingBuffer,
            layerIndex * liveMesoOperatorWeightsLayerUploadBytes,
            liveMesoSeedGridDimension,
            liveMesoSeedGridDimension,
        };
        const SDL_GPUTextureRegion destination{targets[layerIndex],       0U, 0U, 0U, 0U, 0U, liveMesoSeedGridDimension,
                                               liveMesoSeedGridDimension, 1U};
        SDL_UploadToGPUTexture(copyPass, &source, &destination, true);
    }
    SDL_EndGPUCopyPass(copyPass);
    return SDL_SubmitGPUCommandBuffer(uploadCommandBuffer);
}

} // namespace

MesoSurfaceEvolutionPipeline::~MesoSurfaceEvolutionPipeline() {
    shutdown();
}

bool MesoSurfaceEvolutionPipeline::initialize(SDL_GPUDevice* gpuDevice, std::string& errorMessageOut,
                                              bool allocateLegacyMacroMasks, bool allocateScratchImmediately,
                                              bool allocateInternalSeedMasks,
                                              AcquireComputePipelineCallback acquireComputePipeline,
                                              void* acquireComputePipelineContext) {
    gpuDevice_ = gpuDevice;
    allocateLegacyMacroMasks_ = allocateLegacyMacroMasks;
    allocateInternalSeedMasks_ = allocateInternalSeedMasks;
    ownsComputePipelines_ = (acquireComputePipeline == nullptr);
    if (gpuDevice_ == nullptr) {
        errorMessageOut = "SDL_GPUDevice handle is null for MesoSurfaceEvolutionPipeline.";
        return false;
    }

    SDL_GPUSamplerCreateInfo samplerInformation{};
    samplerInformation.min_filter = SDL_GPU_FILTER_NEAREST;
    samplerInformation.mag_filter = SDL_GPU_FILTER_NEAREST;
    samplerInformation.mipmap_mode = SDL_GPU_SAMPLERMIPMAPMODE_NEAREST;
    samplerInformation.address_mode_u = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_v = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.address_mode_w = SDL_GPU_SAMPLERADDRESSMODE_CLAMP_TO_EDGE;
    samplerInformation.min_lod = 0.0f;
    samplerInformation.max_lod = 16.0f;
    nearestClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &samplerInformation);
    SDL_GPUSamplerCreateInfo linearSamplerInformation = samplerInformation;
    linearSamplerInformation.min_filter = SDL_GPU_FILTER_LINEAR;
    linearSamplerInformation.mag_filter = SDL_GPU_FILTER_LINEAR;
    linearSamplerInformation.max_lod = 0.0f;
    linearClampSampler_ = SDL_CreateGPUSampler(gpuDevice_, &linearSamplerInformation);
    if (nearestClampSampler_ == nullptr || linearClampSampler_ == nullptr) {
        errorMessageOut =
            std::format("Failed to create clamp samplers for MesoSurfaceEvolutionPipeline: {}", SDL_GetError());
        shutdown();
        return false;
    }

    const auto resolveComputePipeline =
        [&](const EmbeddedComputePipelineSpecification& specification) noexcept -> SDL_GPUComputePipeline* {
        if (acquireComputePipeline != nullptr) {
            return acquireComputePipeline(acquireComputePipelineContext, specification);
        }
        return createEmbeddedTerrainComputePipeline(gpuDevice_, specification);
    };

    tectonicStratigraphyPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/MesoTectonicAndStratigraphy.comp",
        .readWriteStorageTextureCount = 3U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 5U,
    });
    hydraulicThermalPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/MesoHydraulicAndThermal.comp",
        .readWriteStorageTextureCount = 4U,
        .uniformBufferCount = 1U,
        .threadCountX = 16U,
        .threadCountY = 16U,
        .threadCountZ = 1U,
        .samplerCount = 8U,
    });
    surfaceTransportPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/MesoSurfaceTransportOperators.comp",
        .readWriteStorageTextureCount = 2U,
        .uniformBufferCount = 1U,
        .threadCountX = 16U,
        .threadCountY = 16U,
        .threadCountZ = 1U,
        .samplerCount = 8U,
    });
    extendedOperatorsPipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/MesoExtendedOperators.comp",
        .readWriteStorageTextureCount = 4U,
        .uniformBufferCount = 1U,
        .threadCountX = 16U,
        .threadCountY = 16U,
        .threadCountZ = 1U,
        .samplerCount = 11U,
    });
    maskFinalizePipeline_ = resolveComputePipeline(EmbeddedComputePipelineSpecification{
        .resourcePath = "shader/meso-evolution/MesoMaskFinalize.comp",
        .readWriteStorageTextureCount = 5U,
        .uniformBufferCount = 1U,
        .threadCountX = 8U,
        .threadCountY = 8U,
        .threadCountZ = 1U,
        .samplerCount = 6U,
    });
    if (tectonicStratigraphyPipeline_ == nullptr || hydraulicThermalPipeline_ == nullptr ||
        surfaceTransportPipeline_ == nullptr || extendedOperatorsPipeline_ == nullptr ||
        maskFinalizePipeline_ == nullptr) {
        errorMessageOut =
            std::format("Failed to create MesoSurfaceEvolutionPipeline compute shaders: {}", SDL_GetError());
        shutdown();
        return false;
    }

    // Separate read-only sampled dummy textures (SRV) from write-only storage dummy textures (UAV) so zero texture
    // is ever bound simultaneously as both Sampler and RW Storage in any compute pass (Vulkan/D3D12 layout validity).
    dummyStorageRgba8Texture_ =
        createMesoEvolutionDummyTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, mesoDummyTextureDimension,
                                        SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE);
    dummyStorageRgba16fTexture_ =
        createMesoEvolutionDummyTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoDummyTextureDimension,
                                        SDL_GPU_TEXTUREUSAGE_COMPUTE_STORAGE_WRITE);
    dummySampledRgba8Texture_ = createMesoEvolutionDummyTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, mesoDummyTextureDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    dummySampledRgba16fTexture_ = createMesoEvolutionDummyTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoDummyTextureDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    operatorWeightsATexture_ = createMesoEvolutionDummyTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                               liveMesoSeedGridDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    operatorWeightsBTexture_ = createMesoEvolutionDummyTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                               liveMesoSeedGridDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    operatorWeightsCTexture_ = createMesoEvolutionDummyTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                               liveMesoSeedGridDimension, SDL_GPU_TEXTUREUSAGE_SAMPLER);
    const SDL_GPUTransferBufferCreateInfo operatorWeightsTransferDescription{
        .usage = SDL_GPU_TRANSFERBUFFERUSAGE_UPLOAD,
        .size = liveMesoOperatorWeightsTotalUploadBytes,
        .props = 0U,
    };
    operatorWeightsUploadTransferBuffer_ = SDL_CreateGPUTransferBuffer(gpuDevice_, &operatorWeightsTransferDescription);
    if (dummyStorageRgba8Texture_ == nullptr || dummyStorageRgba16fTexture_ == nullptr ||
        dummySampledRgba8Texture_ == nullptr || dummySampledRgba16fTexture_ == nullptr ||
        operatorWeightsATexture_ == nullptr || operatorWeightsBTexture_ == nullptr ||
        operatorWeightsCTexture_ == nullptr || operatorWeightsUploadTransferBuffer_ == nullptr ||
        !initializeZeroedSampledDummyTextures(gpuDevice_, dummySampledRgba8Texture_, dummySampledRgba16fTexture_,
                                              mesoDummyTextureDimension) ||
        !initializeUnitOperatorWeightTextures(gpuDevice_, operatorWeightsUploadTransferBuffer_,
                                              operatorWeightsATexture_, operatorWeightsBTexture_,
                                              operatorWeightsCTexture_)) {
        errorMessageOut =
            std::format("Failed to allocate MesoSurfaceEvolutionPipeline persistent textures: {}", SDL_GetError());
        shutdown();
        return false;
    }
    allocatedPersistentGpuBytes_ =
        2ULL * static_cast<std::size_t>(mesoDummyTextureDimension) * mesoDummyTextureDimension * (4ULL + 8ULL) +
        2ULL * static_cast<std::size_t>(liveMesoOperatorWeightsTotalUploadBytes);

    if (allocateScratchImmediately && !ensureScratchTexturesAllocated(&errorMessageOut)) {
        shutdown();
        return false;
    }
    return true;
}

bool MesoSurfaceEvolutionPipeline::ensureScratchTexturesAllocated(std::string* errorMessageOut) {
    if (scratchTexturesAllocated_) {
        return true;
    }
    if (gpuDevice_ == nullptr) {
        if (errorMessageOut != nullptr) {
            *errorMessageOut = "SDL_GPUDevice handle is null for MesoSurfaceEvolutionPipeline scratch allocation.";
        }
        return false;
    }

    elevationFineTextureA_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionFineDimension);
    elevationFineTextureB_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionFineDimension);
    seedElevationFineTexture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionFineDimension);
    flowFineTextureA_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                          mesoEvolutionFineDimension);
    flowFineTextureB_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                          mesoEvolutionFineDimension);
    surfaceMaterialFineTextureA_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionFineDimension);
    surfaceMaterialFineTextureB_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionFineDimension);
    extendedStateFineTextureA_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                                   mesoEvolutionFineDimension);
    extendedStateFineTextureB_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                                   mesoEvolutionFineDimension);
    if (allocateInternalSeedMasks_) {
        seedMasksFineTexture_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                                  mesoEvolutionFineDimension);
    }
    if (allocateLegacyMacroMasks_) {
        legacyMacroMasksTexture_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                                     mesoEvolutionFineDimension);
    }

    elevationCoarseTextureA_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionCoarseDimension);
    elevationCoarseTextureB_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionCoarseDimension);
    baseElevationCoarseTexture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionCoarseDimension);
    flowCoarseTextureA_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                            mesoEvolutionCoarseDimension);
    flowCoarseTextureB_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT,
                                                            mesoEvolutionCoarseDimension);
    surfaceMaterialCoarseTextureA_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionCoarseDimension);
    surfaceMaterialCoarseTextureB_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionCoarseDimension);
    extendedStateCoarseTextureA_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionCoarseDimension);
    extendedStateCoarseTextureB_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionCoarseDimension);
    transientFlowCoarseTextureA_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionCoarseDimension);
    transientFlowCoarseTextureB_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionCoarseDimension);
    seedMasksCoarseTexture_ = createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM,
                                                                mesoEvolutionCoarseDimension);

    const std::array<SDL_GPUTexture*, 21U> requiredTextures{
        elevationFineTextureA_,
        elevationFineTextureB_,
        seedElevationFineTexture_,
        flowFineTextureA_,
        flowFineTextureB_,
        surfaceMaterialFineTextureA_,
        surfaceMaterialFineTextureB_,
        extendedStateFineTextureA_,
        extendedStateFineTextureB_,
        elevationCoarseTextureA_,
        elevationCoarseTextureB_,
        baseElevationCoarseTexture_,
        flowCoarseTextureA_,
        flowCoarseTextureB_,
        surfaceMaterialCoarseTextureA_,
        surfaceMaterialCoarseTextureB_,
        extendedStateCoarseTextureA_,
        extendedStateCoarseTextureB_,
        transientFlowCoarseTextureA_,
        transientFlowCoarseTextureB_,
        seedMasksCoarseTexture_,
    };
    bool allocationSucceeded = (!allocateLegacyMacroMasks_ || legacyMacroMasksTexture_ != nullptr) &&
                               (!allocateInternalSeedMasks_ || seedMasksFineTexture_ != nullptr);
    for (SDL_GPUTexture* texture : requiredTextures) {
        if (texture == nullptr) {
            allocationSucceeded = false;
            break;
        }
    }
    if (!allocationSucceeded) {
        if (errorMessageOut != nullptr) {
            *errorMessageOut =
                std::format("Failed to allocate MesoSurfaceEvolutionPipeline textures: {}", SDL_GetError());
        }
        releaseScratchTextures();
        return false;
    }

    constexpr std::size_t finePixelCount =
        static_cast<std::size_t>(mesoEvolutionFineDimension) * mesoEvolutionFineDimension;
    constexpr std::size_t coarsePixelCount =
        static_cast<std::size_t>(mesoEvolutionCoarseDimension) * mesoEvolutionCoarseDimension;
    // Fine: 3x R32F + 6x RGBA16F (+ optional RGBA8 seedMasksFine and legacyMacroMasks).
    // Coarse: 3x R32F + 1x RGBA8 + 8x RGBA16F.
    const std::size_t fineBytesPerPixelSum =
        (3ULL + (allocateInternalSeedMasks_ ? 1ULL : 0ULL) + (allocateLegacyMacroMasks_ ? 1ULL : 0ULL)) * 4ULL +
        6ULL * 8ULL;
    constexpr std::size_t coarseBytesPerPixelSum = (3ULL + 1ULL) * 4ULL + 8ULL * 8ULL;
    allocatedScratchGpuBytes_ = finePixelCount * fineBytesPerPixelSum + coarsePixelCount * coarseBytesPerPixelSum;
    scratchTexturesAllocated_ = true;
    return true;
}

void MesoSurfaceEvolutionPipeline::releaseScratchTextures() noexcept {
    if (gpuDevice_ != nullptr) {
        for (SDL_GPUTexture** slot : {&elevationFineTextureA_,
                                      &elevationFineTextureB_,
                                      &seedElevationFineTexture_,
                                      &flowFineTextureA_,
                                      &flowFineTextureB_,
                                      &surfaceMaterialFineTextureA_,
                                      &surfaceMaterialFineTextureB_,
                                      &extendedStateFineTextureA_,
                                      &extendedStateFineTextureB_,
                                      &seedMasksFineTexture_,
                                      &legacyMacroMasksTexture_,
                                      &elevationCoarseTextureA_,
                                      &elevationCoarseTextureB_,
                                      &baseElevationCoarseTexture_,
                                      &flowCoarseTextureA_,
                                      &flowCoarseTextureB_,
                                      &surfaceMaterialCoarseTextureA_,
                                      &surfaceMaterialCoarseTextureB_,
                                      &extendedStateCoarseTextureA_,
                                      &extendedStateCoarseTextureB_,
                                      &transientFlowCoarseTextureA_,
                                      &transientFlowCoarseTextureB_,
                                      &seedMasksCoarseTexture_}) {
            if (*slot != nullptr) {
                SDL_ReleaseGPUTexture(gpuDevice_, *slot);
                *slot = nullptr;
            }
        }
    }
    finalizedWaterSurfaceTexture_ = nullptr;
    finalizedPrimaryMasksTexture_ = nullptr;
    finalizedSecondaryMasksTexture_ = nullptr;
    finalizedTertiaryMasksTexture_ = nullptr;
    allocatedScratchGpuBytes_ = 0U;
    scratchTexturesAllocated_ = false;
    lastOutputElevationInTextureB_ = false;
}

void MesoSurfaceEvolutionPipeline::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    releaseScratchTextures();
    for (SDL_GPUComputePipeline** slot :
         {&tectonicStratigraphyPipeline_, &hydraulicThermalPipeline_, &surfaceTransportPipeline_,
          &extendedOperatorsPipeline_, &maskFinalizePipeline_}) {
        if (*slot != nullptr) {
            if (ownsComputePipelines_) {
                SDL_ReleaseGPUComputePipeline(gpuDevice_, *slot);
            }
            *slot = nullptr;
        }
    }
    for (SDL_GPUTexture** slot : {&dummyStorageRgba8Texture_, &dummyStorageRgba16fTexture_, &dummySampledRgba8Texture_,
                                  &dummySampledRgba16fTexture_, &operatorWeightsATexture_, &operatorWeightsBTexture_,
                                  &operatorWeightsCTexture_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    if (operatorWeightsUploadTransferBuffer_ != nullptr) {
        SDL_ReleaseGPUTransferBuffer(gpuDevice_, operatorWeightsUploadTransferBuffer_);
        operatorWeightsUploadTransferBuffer_ = nullptr;
    }
    if (nearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, nearestClampSampler_);
        nearestClampSampler_ = nullptr;
    }
    if (linearClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, linearClampSampler_);
        linearClampSampler_ = nullptr;
    }
    allocatedPersistentGpuBytes_ = 0U;
    ownsComputePipelines_ = true;
    lastOutputElevationInTextureB_ = false;
    gpuDevice_ = nullptr;
}

bool MesoSurfaceEvolutionPipeline::copyTexture2D(SDL_GPUCommandBuffer* commandBuffer, SDL_GPUTexture* sourceTexture,
                                                 SDL_GPUTexture* destinationTexture, std::uint32_t dimension,
                                                 bool cycleDestination) const noexcept {
    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const SDL_GPUTextureLocation sourceLocation{
        .texture = sourceTexture, .mip_level = 0U, .layer = 0U, .x = 0U, .y = 0U, .z = 0U};
    const SDL_GPUTextureLocation destinationLocation{
        .texture = destinationTexture, .mip_level = 0U, .layer = 0U, .x = 0U, .y = 0U, .z = 0U};
    SDL_CopyGPUTextureToTexture(copyPass, &sourceLocation, &destinationLocation, dimension, dimension, 1U,
                                cycleDestination);
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

bool MesoSurfaceEvolutionPipeline::uploadOperatorWeightMaps(
    SDL_GPUCommandBuffer* commandBuffer, std::span<const std::uint32_t> operatorWeightsARgba8,
    std::span<const std::uint32_t> operatorWeightsBRgba8,
    std::span<const std::uint32_t> operatorWeightsCRgba8) noexcept {
    constexpr std::size_t expectedTexelCount =
        static_cast<std::size_t>(liveMesoSeedGridDimension) * static_cast<std::size_t>(liveMesoSeedGridDimension);
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || operatorWeightsUploadTransferBuffer_ == nullptr ||
        operatorWeightsATexture_ == nullptr || operatorWeightsBTexture_ == nullptr ||
        operatorWeightsCTexture_ == nullptr || operatorWeightsARgba8.size() < expectedTexelCount ||
        operatorWeightsBRgba8.size() < expectedTexelCount || operatorWeightsCRgba8.size() < expectedTexelCount) {
        return false;
    }
    void* mappedMemory = SDL_MapGPUTransferBuffer(gpuDevice_, operatorWeightsUploadTransferBuffer_, true);
    if (mappedMemory == nullptr) {
        return false;
    }
    auto* mappedBytes = static_cast<std::byte*>(mappedMemory);
    std::memcpy(mappedBytes, operatorWeightsARgba8.data(), liveMesoOperatorWeightsLayerUploadBytes);
    std::memcpy(mappedBytes + liveMesoOperatorWeightsLayerUploadBytes, operatorWeightsBRgba8.data(),
                liveMesoOperatorWeightsLayerUploadBytes);
    std::memcpy(mappedBytes + liveMesoOperatorWeightsLayerUploadBytes * 2U, operatorWeightsCRgba8.data(),
                liveMesoOperatorWeightsLayerUploadBytes);
    SDL_UnmapGPUTransferBuffer(gpuDevice_, operatorWeightsUploadTransferBuffer_);

    SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
    if (copyPass == nullptr) {
        return false;
    }
    const std::array<SDL_GPUTexture*, 3U> targets{operatorWeightsATexture_, operatorWeightsBTexture_,
                                                  operatorWeightsCTexture_};
    for (std::uint32_t layerIndex = 0U; layerIndex < 3U; ++layerIndex) {
        const SDL_GPUTextureTransferInfo source{
            .transfer_buffer = operatorWeightsUploadTransferBuffer_,
            .offset = layerIndex * liveMesoOperatorWeightsLayerUploadBytes,
            .pixels_per_row = liveMesoSeedGridDimension,
            .rows_per_layer = liveMesoSeedGridDimension,
        };
        const SDL_GPUTextureRegion destination{
            .texture = targets[layerIndex],
            .mip_level = 0U,
            .layer = 0U,
            .x = 0U,
            .y = 0U,
            .z = 0U,
            .w = liveMesoSeedGridDimension,
            .h = liveMesoSeedGridDimension,
            .d = 1U,
        };
        SDL_UploadToGPUTexture(copyPass, &source, &destination, true);
    }
    SDL_EndGPUCopyPass(copyPass);
    return true;
}

bool MesoSurfaceEvolutionPipeline::recordEvolutionBake(SDL_GPUCommandBuffer* commandBuffer,
                                                       const MesoEvolutionRecipe& recipe,
                                                       SDL_GPUTexture* externalSeedElevationTexture,
                                                       SDL_GPUTexture* externalSeedMasksTexture) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || tectonicStratigraphyPipeline_ == nullptr) {
        return false;
    }
    if (!ensureScratchTexturesAllocated()) {
        return false;
    }
    const bool hasExternalSeed = (externalSeedElevationTexture != nullptr);
    SDL_GPUTexture* activeSeedMasksTexture =
        (externalSeedMasksTexture != nullptr)
            ? externalSeedMasksTexture
            : (seedMasksFineTexture_ != nullptr ? seedMasksFineTexture_ : dummySampledRgba8Texture_);
    if (!hasExternalSeed && seedMasksFineTexture_ == nullptr) {
        return false;
    }
    bool activeElevationIsB = false;
    bool activeMaterialIsB = false;
    bool activeFlowIsB = false;
    bool activeExtendedStateIsB = false;
    bool hasExtendedState = false;

    if (!recordTectonicAndStratigraphyPasses(commandBuffer, recipe, externalSeedElevationTexture,
                                             activeSeedMasksTexture, activeElevationIsB, activeMaterialIsB)) {
        return false;
    }

    if (recipe.hydraulicErosionAndAlluvial.weight > 0.0F) {
        if (!recordHydraulicAndAlluvialPasses(commandBuffer, recipe, activeSeedMasksTexture, activeElevationIsB,
                                              activeMaterialIsB, activeFlowIsB)) {
            return false;
        }
    }

    if (recipe.glacialTrough.weight > 0.0F && recipe.glacialTrough.iterationCount > 0U) {
        const std::uint32_t fineSteps = std::min(recipe.glacialTrough.iterationCount, 4U);
        if (!recordCoarseToFineTransportPass(commandBuffer, recipe, 0U, recipe.glacialTrough.iterationCount, fineSteps,
                                             recipe.glacialTrough.weight, activeElevationIsB, activeMaterialIsB)) {
            return false;
        }
    }

    if (recipe.coastalAbrasionAndDrift.weight > 0.0F && recipe.coastalAbrasionAndDrift.iterationCount > 0U) {
        if (!recordCoarseToFineTransportPass(commandBuffer, recipe, 2U, recipe.coastalAbrasionAndDrift.iterationCount,
                                             5U, recipe.coastalAbrasionAndDrift.weight, activeElevationIsB,
                                             activeMaterialIsB)) {
            return false;
        }
    }

    if (recipe.aeolianTransport.weight > 0.0F && recipe.aeolianTransport.iterationCount > 0U) {
        const std::uint32_t fineSteps = (recipe.aeolianTransport.weight >= 0.75F) ? 7U : 3U;
        if (!recordCoarseToFineTransportPass(commandBuffer, recipe, 1U, recipe.aeolianTransport.iterationCount,
                                             fineSteps, recipe.aeolianTransport.weight, activeElevationIsB,
                                             activeMaterialIsB)) {
            return false;
        }
    }

    if (recipe.karstDissolution.weight > 0.0F && recipe.karstDissolution.iterationCount > 0U) {
        if (!recordKarstDissolutionPass(commandBuffer, recipe, activeElevationIsB, activeMaterialIsB,
                                        activeExtendedStateIsB, hasExtendedState)) {
            return false;
        }
    }

    if (recipe.effusiveFlowAndTephra.weight > 0.0F && recipe.effusiveFlowAndTephra.iterationCount > 0U) {
        if (!recordEffusiveAndTephraPass(commandBuffer, recipe, activeElevationIsB, activeMaterialIsB,
                                         activeExtendedStateIsB, hasExtendedState)) {
            return false;
        }
    }

    if (recipe.freezeThawAndExfoliation.weight > 0.0F && recipe.freezeThawAndExfoliation.iterationCount > 0U) {
        if (!recordFreezeThawAndExfoliationPass(commandBuffer, recipe, activeElevationIsB, activeMaterialIsB,
                                                activeExtendedStateIsB, hasExtendedState)) {
            return false;
        }
    }

    if (recipe.massWastingLandslide.weight > 0.0F && recipe.massWastingLandslide.iterationCount > 0U) {
        if (!recordMassWastingLandslidePass(commandBuffer, recipe, activeElevationIsB, activeMaterialIsB,
                                            activeExtendedStateIsB, hasExtendedState)) {
            return false;
        }
    }

    if (recipe.thermalTalus.weight > 0.0F && recipe.thermalTalus.iterationCount > 0U) {
        if (!recordStandaloneThermalPass(commandBuffer, recipe, activeSeedMasksTexture, activeElevationIsB,
                                         activeMaterialIsB, activeFlowIsB)) {
            return false;
        }
    }

    if (!recordMaskFinalizePass(commandBuffer, recipe, hasExternalSeed, activeSeedMasksTexture, activeElevationIsB,
                                activeMaterialIsB, activeFlowIsB, activeExtendedStateIsB, hasExtendedState)) {
        return false;
    }

    lastOutputElevationInTextureB_ = activeElevationIsB;
    return true;
}

MesoEvolutionOutputs MesoSurfaceEvolutionPipeline::outputs() const noexcept {
    return MesoEvolutionOutputs{
        .elevationMetersTexture = lastOutputElevationInTextureB_ ? elevationFineTextureB_ : elevationFineTextureA_,
        .waterSurfaceElevationTexture = finalizedWaterSurfaceTexture_,
        .primaryPhysicalMasksTexture = finalizedPrimaryMasksTexture_,
        .secondaryPhysicalMasksTexture = finalizedSecondaryMasksTexture_,
        .tertiaryPhysicalMasksTexture = finalizedTertiaryMasksTexture_,
        .legacyMacroMasksTexture = legacyMacroMasksTexture_,
        .gridDimension = mesoEvolutionFineDimension,
    };
}

} // namespace derivean::terrain::meso_evolution
