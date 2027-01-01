// Cohesive RAII lifecycle & top-level operator scheduling (~363 lines) for MesoSurfaceEvolutionPipeline; owns all GPU
// compute pipelines, ping-pong scratch textures, and conditional zero-work dispatch ordering for Operators 1..11.
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"

#include "meso-evolution/fn/MesoEvolutionPipelineHelpers.hpp"
#include "resource/fn/TerrainComputePipelineLoading.hpp"

#include <array>
#include <format>

namespace derivean::terrain::meso_evolution {

MesoSurfaceEvolutionPipeline::~MesoSurfaceEvolutionPipeline() {
    shutdown();
}

bool MesoSurfaceEvolutionPipeline::initialize(SDL_GPUDevice* gpuDevice, std::string& errorMessageOut) {
    gpuDevice_ = gpuDevice;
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
    if (nearestClampSampler_ == nullptr) {
        errorMessageOut =
            std::format("Failed to create nearest clamp sampler for MesoSurfaceEvolutionPipeline: {}", SDL_GetError());
        shutdown();
        return false;
    }

    tectonicStratigraphyPipeline_ = createEmbeddedTerrainComputePipeline(
        gpuDevice_, EmbeddedComputePipelineSpecification{
                        .resourcePath = "shader/meso-evolution/MesoTectonicAndStratigraphy.comp",
                        .readWriteStorageTextureCount = 3U,
                        .uniformBufferCount = 1U,
                        .threadCountX = 8U,
                        .threadCountY = 8U,
                        .threadCountZ = 1U,
                        .samplerCount = 2U,
                    });
    hydraulicThermalPipeline_ = createEmbeddedTerrainComputePipeline(
        gpuDevice_, EmbeddedComputePipelineSpecification{
                        .resourcePath = "shader/meso-evolution/MesoHydraulicAndThermal.comp",
                        .readWriteStorageTextureCount = 4U,
                        .uniformBufferCount = 1U,
                        .threadCountX = 16U,
                        .threadCountY = 16U,
                        .threadCountZ = 1U,
                        .samplerCount = 5U,
                    });
    surfaceTransportPipeline_ = createEmbeddedTerrainComputePipeline(
        gpuDevice_, EmbeddedComputePipelineSpecification{
                        .resourcePath = "shader/meso-evolution/MesoSurfaceTransportOperators.comp",
                        .readWriteStorageTextureCount = 2U,
                        .uniformBufferCount = 1U,
                        .threadCountX = 16U,
                        .threadCountY = 16U,
                        .threadCountZ = 1U,
                        .samplerCount = 5U,
                    });
    extendedOperatorsPipeline_ = createEmbeddedTerrainComputePipeline(
        gpuDevice_, EmbeddedComputePipelineSpecification{
                        .resourcePath = "shader/meso-evolution/MesoExtendedOperators.comp",
                        .readWriteStorageTextureCount = 4U,
                        .uniformBufferCount = 1U,
                        .threadCountX = 16U,
                        .threadCountY = 16U,
                        .threadCountZ = 1U,
                        .samplerCount = 8U,
                    });
    maskFinalizePipeline_ = createEmbeddedTerrainComputePipeline(
        gpuDevice_, EmbeddedComputePipelineSpecification{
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

    elevationFineTextureA_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionFineDimension);
    elevationFineTextureB_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionFineDimension);
    seedElevationFineTexture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R32_FLOAT, mesoEvolutionFineDimension);
    waterSurfaceElevationTexture_ =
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
    seedMasksFineTexture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, mesoEvolutionFineDimension);
    primaryPhysicalMasksTexture_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionFineDimension);
    secondaryPhysicalMasksTexture_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionFineDimension);
    tertiaryPhysicalMasksTexture_ = createMesoEvolutionStorageTexture(
        gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, mesoEvolutionFineDimension);
    legacyMacroMasksTexture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, mesoEvolutionFineDimension);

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
    dummyStorageRgba8Texture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R8G8B8A8_UNORM, 16U);
    dummyStorageRgba16fTexture_ =
        createMesoEvolutionStorageTexture(gpuDevice_, SDL_GPU_TEXTUREFORMAT_R16G16B16A16_FLOAT, 16U);

    const std::array<SDL_GPUTexture*, 29U> allTextures{
        elevationFineTextureA_,
        elevationFineTextureB_,
        seedElevationFineTexture_,
        waterSurfaceElevationTexture_,
        flowFineTextureA_,
        flowFineTextureB_,
        surfaceMaterialFineTextureA_,
        surfaceMaterialFineTextureB_,
        extendedStateFineTextureA_,
        extendedStateFineTextureB_,
        seedMasksFineTexture_,
        primaryPhysicalMasksTexture_,
        secondaryPhysicalMasksTexture_,
        tertiaryPhysicalMasksTexture_,
        legacyMacroMasksTexture_,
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
        dummyStorageRgba8Texture_,
        dummyStorageRgba16fTexture_,
    };
    for (SDL_GPUTexture* texture : allTextures) {
        if (texture == nullptr) {
            errorMessageOut =
                std::format("Failed to allocate MesoSurfaceEvolutionPipeline textures: {}", SDL_GetError());
            shutdown();
            return false;
        }
    }
    return true;
}

void MesoSurfaceEvolutionPipeline::shutdown() noexcept {
    if (gpuDevice_ == nullptr) {
        return;
    }
    SDL_WaitForGPUIdle(gpuDevice_);
    for (SDL_GPUComputePipeline** slot :
         {&tectonicStratigraphyPipeline_, &hydraulicThermalPipeline_, &surfaceTransportPipeline_,
          &extendedOperatorsPipeline_, &maskFinalizePipeline_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUComputePipeline(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    for (SDL_GPUTexture** slot : {&elevationFineTextureA_,
                                  &elevationFineTextureB_,
                                  &seedElevationFineTexture_,
                                  &waterSurfaceElevationTexture_,
                                  &flowFineTextureA_,
                                  &flowFineTextureB_,
                                  &surfaceMaterialFineTextureA_,
                                  &surfaceMaterialFineTextureB_,
                                  &extendedStateFineTextureA_,
                                  &extendedStateFineTextureB_,
                                  &seedMasksFineTexture_,
                                  &primaryPhysicalMasksTexture_,
                                  &secondaryPhysicalMasksTexture_,
                                  &tertiaryPhysicalMasksTexture_,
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
                                  &seedMasksCoarseTexture_,
                                  &dummyStorageRgba8Texture_,
                                  &dummyStorageRgba16fTexture_}) {
        if (*slot != nullptr) {
            SDL_ReleaseGPUTexture(gpuDevice_, *slot);
            *slot = nullptr;
        }
    }
    if (nearestClampSampler_ != nullptr) {
        SDL_ReleaseGPUSampler(gpuDevice_, nearestClampSampler_);
        nearestClampSampler_ = nullptr;
    }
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

bool MesoSurfaceEvolutionPipeline::recordEvolutionBake(SDL_GPUCommandBuffer* commandBuffer,
                                                       const MesoEvolutionRecipe& recipe,
                                                       SDL_GPUTexture* externalSeedElevationTexture,
                                                       SDL_GPUTexture* externalSeedMasksTexture) {
    if (gpuDevice_ == nullptr || commandBuffer == nullptr || tectonicStratigraphyPipeline_ == nullptr) {
        return false;
    }
    const bool hasExternalSeed = (externalSeedElevationTexture != nullptr);
    bool activeElevationIsB = false;
    bool activeMaterialIsB = false;
    bool activeFlowIsB = false;
    bool activeExtendedStateIsB = false;
    bool hasExtendedState = false;

    if (!recordTectonicAndStratigraphyPasses(commandBuffer, recipe, externalSeedElevationTexture,
                                             externalSeedMasksTexture, activeElevationIsB, activeMaterialIsB)) {
        return false;
    }

    if (recipe.hydraulicErosionAndAlluvial.weight > 0.0F) {
        if (!recordHydraulicAndAlluvialPasses(commandBuffer, recipe, activeElevationIsB, activeMaterialIsB,
                                              activeFlowIsB)) {
            return false;
        }
    }

    if (recipe.glacialTrough.weight > 0.0F && recipe.glacialTrough.iterationCount > 0U) {
        const std::uint32_t fineSteps = std::min(recipe.glacialTrough.iterationCount, 4U);
        if (!recordCoarseToFineTransportPass(commandBuffer, recipe, 0U, recipe.glacialTrough.iterationCount, fineSteps,
                                             recipe.glacialTrough.weight, activeElevationIsB, activeMaterialIsB,
                                             activeFlowIsB)) {
            return false;
        }
    }

    if (recipe.coastalAbrasionAndDrift.weight > 0.0F && recipe.coastalAbrasionAndDrift.iterationCount > 0U) {
        if (!recordCoarseToFineTransportPass(commandBuffer, recipe, 2U, recipe.coastalAbrasionAndDrift.iterationCount,
                                             5U, recipe.coastalAbrasionAndDrift.weight, activeElevationIsB,
                                             activeMaterialIsB, activeFlowIsB)) {
            return false;
        }
    }

    if (recipe.aeolianTransport.weight > 0.0F && recipe.aeolianTransport.iterationCount > 0U) {
        const std::uint32_t fineSteps = (recipe.aeolianTransport.weight >= 0.75F) ? 7U : 3U;
        if (!recordCoarseToFineTransportPass(commandBuffer, recipe, 1U, recipe.aeolianTransport.iterationCount,
                                             fineSteps, recipe.aeolianTransport.weight, activeElevationIsB,
                                             activeMaterialIsB, activeFlowIsB)) {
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
        if (!recordStandaloneThermalPass(commandBuffer, recipe, activeElevationIsB, activeMaterialIsB, activeFlowIsB)) {
            return false;
        }
    }

    if (!recordMaskFinalizePass(commandBuffer, recipe, hasExternalSeed, activeElevationIsB, activeMaterialIsB,
                                activeFlowIsB, activeExtendedStateIsB, hasExtendedState)) {
        return false;
    }

    lastOutputElevationInTextureB_ = activeElevationIsB;
    return true;
}

MesoEvolutionOutputs MesoSurfaceEvolutionPipeline::outputs() const noexcept {
    return MesoEvolutionOutputs{
        .elevationMetersTexture = lastOutputElevationInTextureB_ ? elevationFineTextureB_ : elevationFineTextureA_,
        .waterSurfaceElevationTexture = waterSurfaceElevationTexture_,
        .primaryPhysicalMasksTexture = primaryPhysicalMasksTexture_,
        .secondaryPhysicalMasksTexture = secondaryPhysicalMasksTexture_,
        .tertiaryPhysicalMasksTexture = tertiaryPhysicalMasksTexture_,
        .legacyMacroMasksTexture = legacyMacroMasksTexture_,
        .gridDimension = mesoEvolutionFineDimension,
    };
}

} // namespace derivean::terrain::meso_evolution
