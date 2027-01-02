// Cohesive pass-recording implementation (483 lines) for Operators 1..7 and MaskFinalize of
// MesoSurfaceEvolutionPipeline (tectonic/stratigraphy, multi-scale hydraulic/alluvial, glacial/coastal/aeolian
// transport, standalone thermal talus, and 12-channel physical mask finalization).
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"

#include "meso-evolution/fn/MesoEvolutionPipelineHelpers.hpp"

#include <array>

namespace derivean::terrain::meso_evolution {

bool MesoSurfaceEvolutionPipeline::recordTectonicAndStratigraphyPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                                       const MesoEvolutionRecipe& recipe,
                                                                       SDL_GPUTexture* externalSeedElevationTexture,
                                                                       SDL_GPUTexture* activeSeedMasksTexture,
                                                                       bool& activeElevationIsBOut,
                                                                       bool& activeMaterialIsBOut) {
    constexpr std::uint32_t fineGroups8 = mesoEvolutionFineDimension / 8U;
    activeElevationIsBOut = false;
    activeMaterialIsBOut = false;

    const bool hasExternalSeed = (externalSeedElevationTexture != nullptr);
    if (hasExternalSeed) {
        if (!copyTexture2D(commandBuffer, externalSeedElevationTexture, elevationFineTextureA_,
                           mesoEvolutionFineDimension, true) ||
            !copyTexture2D(commandBuffer, externalSeedElevationTexture, seedElevationFineTexture_,
                           mesoEvolutionFineDimension, true)) {
            return false;
        }
    }

    if (!hasExternalSeed || recipe.tectonicUpliftAndFault.weight > 0.0F) {
        SDL_GPUTexture* destinationElevation = hasExternalSeed ? elevationFineTextureB_ : elevationFineTextureA_;
        const std::array<SDL_GPUTextureSamplerBinding, 5U> samplers{{
            {.texture = hasExternalSeed ? elevationFineTextureA_ : seedElevationFineTexture_,
             .sampler = nearestClampSampler_},
            {.texture = hasExternalSeed ? activeSeedMasksTexture : dummySampledRgba8Texture_,
             .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> targets{{
            {.texture = destinationElevation, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = surfaceMaterialFineTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = hasExternalSeed ? dummyStorageRgba8Texture_ : seedMasksFineTexture_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = !hasExternalSeed},
        }};
        const MesoTectonicStratigraphyUniforms uniforms =
            packTectonicAndStratigraphyUniforms(recipe, 0U, mesoEvolutionFineDimension, hasExternalSeed);
        if (!dispatchMesoEvolutionComputePass(commandBuffer, tectonicStratigraphyPipeline_, samplers, targets, uniforms,
                                              fineGroups8)) {
            return false;
        }
        activeElevationIsBOut = hasExternalSeed;
        if (!copyTexture2D(commandBuffer, destinationElevation, seedElevationFineTexture_, mesoEvolutionFineDimension,
                           true)) {
            return false;
        }
    }

    if (recipe.bedrockStratigraphyHardness.weight > 0.0F) {
        SDL_GPUTexture* activeElevation = activeElevationIsBOut ? elevationFineTextureB_ : elevationFineTextureA_;
        SDL_GPUTexture* inactiveElevation = activeElevationIsBOut ? elevationFineTextureA_ : elevationFineTextureB_;
        SDL_GPUTexture* sourceMaterial =
            activeMaterialIsBOut ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
        SDL_GPUTexture* destinationMaterial =
            activeMaterialIsBOut ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_;
        const std::array<SDL_GPUTextureSamplerBinding, 5U> samplers{{
            {.texture = activeElevation, .sampler = nearestClampSampler_},
            {.texture = sourceMaterial, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> targets{{
            {.texture = inactiveElevation, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = destinationMaterial, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = dummyStorageRgba8Texture_, .mip_level = 0U, .layer = 0U, .cycle = false},
        }};
        const MesoTectonicStratigraphyUniforms uniforms =
            packTectonicAndStratigraphyUniforms(recipe, 1U, mesoEvolutionFineDimension, hasExternalSeed);
        if (!dispatchMesoEvolutionComputePass(commandBuffer, tectonicStratigraphyPipeline_, samplers, targets, uniforms,
                                              fineGroups8)) {
            return false;
        }
        activeMaterialIsBOut = !activeMaterialIsBOut;
    }
    return true;
}

bool MesoSurfaceEvolutionPipeline::recordHydraulicAndAlluvialPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                                    const MesoEvolutionRecipe& recipe,
                                                                    SDL_GPUTexture* activeSeedMasksTexture,
                                                                    bool& activeElevationIsB, bool& activeMaterialIsB,
                                                                    bool& activeFlowIsB) {
    constexpr std::uint32_t coarseGroups = mesoEvolutionCoarseDimension / 16U;
    constexpr std::uint32_t fineGroups = mesoEvolutionFineDimension / 16U;

    SDL_GPUTexture* initialFineElevation = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_;
    SDL_GPUTexture* initialFineMaterial =
        activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;

    // 1. Mode 0: Downsample 2048 -> 512 initial state.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = initialFineElevation, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = seedElevationFineTexture_, .sampler = nearestClampSampler_},
            {.texture = activeSeedMasksTexture, .sampler = nearestClampSampler_},
            {.texture = initialFineMaterial, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> outputs{{
            {.texture = elevationCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = flowCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = seedMasksCoarseTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = surfaceMaterialCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
        }};
        if (!dispatchMesoEvolutionComputePass(
                commandBuffer, hydraulicThermalPipeline_, samplers, outputs,
                packHydraulicAndThermalUniforms(recipe, 0U, mesoEvolutionCoarseDimension, 0U), coarseGroups)) {
            return false;
        }
    }

    if (!copyTexture2D(commandBuffer, elevationCoarseTextureA_, baseElevationCoarseTexture_,
                       mesoEvolutionCoarseDimension, true)) {
        return false;
    }

    // 2. Mode 1 (Coarse 512x512 hydraulic + alluvial + thermal ping-pong).
    bool coarseIsB = false;
    for (std::uint32_t iterationIndex = 0U; iterationIndex < recipe.hydraulicErosionAndAlluvial.coarseIterationCount;
         ++iterationIndex) {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = coarseIsB ? elevationCoarseTextureB_ : elevationCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? flowCoarseTextureB_ : flowCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = seedMasksCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureB_ : surfaceMaterialCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> outputs{{
            {.texture = coarseIsB ? elevationCoarseTextureA_ : elevationCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = coarseIsB ? flowCoarseTextureA_ : flowCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = dummyStorageRgba8Texture_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureA_ : surfaceMaterialCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
        }};
        if (!dispatchMesoEvolutionComputePass(
                commandBuffer, hydraulicThermalPipeline_, samplers, outputs,
                packHydraulicAndThermalUniforms(recipe, 1U, mesoEvolutionCoarseDimension, iterationIndex),
                coarseGroups)) {
            return false;
        }
        coarseIsB = !coarseIsB;
    }

    // 3. Mode 2: Bicubic coarse delta upsample 512 -> 2048 preserving crisp 2048x2048 bedrockHardness in t4.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = coarseIsB ? elevationCoarseTextureB_ : elevationCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? flowCoarseTextureB_ : flowCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = initialFineElevation, .sampler = nearestClampSampler_},
            {.texture = initialFineMaterial, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> outputs{{
            {.texture = activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = true},
            {.texture = flowFineTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = dummyStorageRgba8Texture_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = true},
        }};
        if (!dispatchMesoEvolutionComputePass(
                commandBuffer, hydraulicThermalPipeline_, samplers, outputs,
                packHydraulicAndThermalUniforms(recipe, 2U, mesoEvolutionFineDimension, 0U), fineGroups)) {
            return false;
        }
        activeElevationIsB = !activeElevationIsB;
        activeMaterialIsB = !activeMaterialIsB;
        activeFlowIsB = false;
    }

    // 4. Mode 1 (Fine 2048x2048 hydraulic + alluvial + thermal ping-pong).
    return recordFineHydraulicOrThermalLoop(
        commandBuffer, recipe, 1U, recipe.hydraulicErosionAndAlluvial.fineIterationCount, baseElevationCoarseTexture_,
        activeSeedMasksTexture, activeElevationIsB, activeMaterialIsB, activeFlowIsB);
}

bool MesoSurfaceEvolutionPipeline::recordCoarseToFineTransportPass(SDL_GPUCommandBuffer* commandBuffer,
                                                                   const MesoEvolutionRecipe& recipe,
                                                                   std::uint32_t operatorMode,
                                                                   std::uint32_t coarseIterations,
                                                                   std::uint32_t fineIterations, float operatorWeight,
                                                                   bool& activeElevationIsB, bool& activeMaterialIsB) {
    constexpr std::uint32_t coarseGroups = mesoEvolutionCoarseDimension / 16U;
    constexpr std::uint32_t fineGroups = mesoEvolutionFineDimension / 16U;
    SDL_GPUTexture* baseFineElevation = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_;
    SDL_GPUTexture* baseFineMaterial = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;

    // 1. Mode 4: Downsample active 2048 elevation + material -> 512 coarse state.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = baseFineElevation, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = baseFineElevation, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputs{{
            {.texture = elevationCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = surfaceMaterialCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
        }};
        if (!dispatchMesoEvolutionComputePass(
                commandBuffer, surfaceTransportPipeline_, samplers, outputs,
                packTransportOperatorUniforms(recipe, 4U, mesoEvolutionCoarseDimension, 0U, operatorWeight),
                coarseGroups)) {
            return false;
        }
    }

    if (!copyTexture2D(commandBuffer, elevationCoarseTextureA_, baseElevationCoarseTexture_,
                       mesoEvolutionCoarseDimension, true)) {
        return false;
    }

    // 2. Coarse iterative transport passes (512x512).
    bool coarseIsB = false;
    for (std::uint32_t iterationIndex = 0U; iterationIndex < coarseIterations; ++iterationIndex) {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = coarseIsB ? elevationCoarseTextureB_ : elevationCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureB_ : surfaceMaterialCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputs{{
            {.texture = coarseIsB ? elevationCoarseTextureA_ : elevationCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureA_ : surfaceMaterialCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
        }};
        if (!dispatchMesoEvolutionComputePass(commandBuffer, surfaceTransportPipeline_, samplers, outputs,
                                              packTransportOperatorUniforms(recipe, operatorMode,
                                                                            mesoEvolutionCoarseDimension,
                                                                            iterationIndex, operatorWeight),
                                              coarseGroups)) {
            return false;
        }
        coarseIsB = !coarseIsB;
    }

    // 3. Mode 3: Bicubic coarse delta upsample 512 -> 2048 preserving crisp 2048x2048 bedrockHardness in t4.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = coarseIsB ? elevationCoarseTextureB_ : elevationCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureB_ : surfaceMaterialCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = baseFineElevation, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputs{{
            {.texture = activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = true},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = true},
        }};
        if (!dispatchMesoEvolutionComputePass(
                commandBuffer, surfaceTransportPipeline_, samplers, outputs,
                packTransportOperatorUniforms(recipe, 3U, mesoEvolutionFineDimension, 0U, operatorWeight),
                fineGroups)) {
            return false;
        }
        activeElevationIsB = !activeElevationIsB;
        activeMaterialIsB = !activeMaterialIsB;
    }

    // 4. Fine sharpening passes (2048x2048).
    for (std::uint32_t iterationIndex = 0U; iterationIndex < fineIterations; ++iterationIndex) {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 2U> outputs{{
            {.texture = activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
        }};
        if (!dispatchMesoEvolutionComputePass(commandBuffer, surfaceTransportPipeline_, samplers, outputs,
                                              packTransportOperatorUniforms(recipe, operatorMode,
                                                                            mesoEvolutionFineDimension, iterationIndex,
                                                                            operatorWeight),
                                              fineGroups)) {
            return false;
        }
        activeElevationIsB = !activeElevationIsB;
        activeMaterialIsB = !activeMaterialIsB;
    }
    return true;
}

bool MesoSurfaceEvolutionPipeline::recordFineHydraulicOrThermalLoop(
    SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe, std::uint32_t passMode,
    std::uint32_t iterationCount, SDL_GPUTexture* referenceElevationTexture, SDL_GPUTexture* activeSeedMasksTexture,
    bool& activeElevationIsB, bool& activeMaterialIsB, bool& activeFlowIsB) {
    constexpr std::uint32_t fineGroups = mesoEvolutionFineDimension / 16U;
    const bool readPriorFlowTexture = (passMode != 3U) || (recipe.hydraulicErosionAndAlluvial.weight > 0.0F);
    for (std::uint32_t iterationIndex = 0U; iterationIndex < iterationCount; ++iterationIndex) {
        SDL_GPUTexture* flowSamplerTexture = readPriorFlowTexture
                                                 ? (activeFlowIsB ? flowFineTextureB_ : flowFineTextureA_)
                                                 : dummySampledRgba16fTexture_;
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = flowSamplerTexture, .sampler = nearestClampSampler_},
            {.texture = referenceElevationTexture, .sampler = nearestClampSampler_},
            {.texture = activeSeedMasksTexture, .sampler = nearestClampSampler_},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = operatorWeightsATexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsBTexture_, .sampler = linearClampSampler_},
            {.texture = operatorWeightsCTexture_, .sampler = linearClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> outputs{{
            {.texture = activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = activeFlowIsB ? flowFineTextureA_ : flowFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = dummyStorageRgba8Texture_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
        }};
        if (!dispatchMesoEvolutionComputePass(
                commandBuffer, hydraulicThermalPipeline_, samplers, outputs,
                packHydraulicAndThermalUniforms(recipe, passMode, mesoEvolutionFineDimension, iterationIndex),
                fineGroups)) {
            return false;
        }
        activeElevationIsB = !activeElevationIsB;
        activeMaterialIsB = !activeMaterialIsB;
        activeFlowIsB = !activeFlowIsB;
    }
    return true;
}

bool MesoSurfaceEvolutionPipeline::recordStandaloneThermalPass(SDL_GPUCommandBuffer* commandBuffer,
                                                               const MesoEvolutionRecipe& recipe,
                                                               SDL_GPUTexture* activeSeedMasksTexture,
                                                               bool& activeElevationIsB, bool& activeMaterialIsB,
                                                               bool& activeFlowIsB) {
    return recordFineHydraulicOrThermalLoop(commandBuffer, recipe, 3U, recipe.thermalTalus.iterationCount,
                                            seedElevationFineTexture_, activeSeedMasksTexture, activeElevationIsB,
                                            activeMaterialIsB, activeFlowIsB);
}

bool MesoSurfaceEvolutionPipeline::recordMaskFinalizePass(SDL_GPUCommandBuffer* commandBuffer,
                                                          const MesoEvolutionRecipe& recipe, bool hasExternalSeed,
                                                          SDL_GPUTexture* activeSeedMasksTexture,
                                                          bool activeElevationIsB, bool activeMaterialIsB,
                                                          bool activeFlowIsB, bool activeExtendedStateIsB,
                                                          bool hasExtendedState) {
    constexpr std::uint32_t fineGroups8 = mesoEvolutionFineDimension / 8U;
    SDL_GPUTexture* activeElevationTexture = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_;
    SDL_GPUTexture* inactiveElevationTexture = activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_;
    SDL_GPUTexture* activeFlowTexture = (recipe.hydraulicErosionAndAlluvial.weight > 0.0F)
                                            ? (activeFlowIsB ? flowFineTextureB_ : flowFineTextureA_)
                                            : dummySampledRgba16fTexture_;
    SDL_GPUTexture* inactiveFlowTexture = activeFlowIsB ? flowFineTextureA_ : flowFineTextureB_;
    SDL_GPUTexture* activeMaterialTexture =
        activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
    SDL_GPUTexture* inactiveMaterialTexture =
        activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_;
    SDL_GPUTexture* activeExtendedTexture =
        hasExtendedState ? (activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_)
                         : dummySampledRgba16fTexture_;
    SDL_GPUTexture* inactiveExtendedTexture =
        activeExtendedStateIsB ? extendedStateFineTextureA_ : extendedStateFineTextureB_;

    const std::array<SDL_GPUTextureSamplerBinding, 6U> samplers{{
        {.texture = activeElevationTexture, .sampler = nearestClampSampler_},
        {.texture = activeFlowTexture, .sampler = nearestClampSampler_},
        {.texture = activeMaterialTexture, .sampler = nearestClampSampler_},
        {.texture = activeSeedMasksTexture, .sampler = nearestClampSampler_},
        {.texture = seedElevationFineTexture_, .sampler = nearestClampSampler_},
        {.texture = activeExtendedTexture, .sampler = nearestClampSampler_},
    }};
    const bool writeLegacyMacroMasks = allocateLegacyMacroMasks_ && (legacyMacroMasksTexture_ != nullptr);
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 5U> outputs{{
        {.texture = inactiveFlowTexture, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = inactiveMaterialTexture, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = writeLegacyMacroMasks ? legacyMacroMasksTexture_ : dummyStorageRgba8Texture_,
         .mip_level = 0U,
         .layer = 0U,
         .cycle = writeLegacyMacroMasks},
        {.texture = inactiveElevationTexture, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = inactiveExtendedTexture, .mip_level = 0U, .layer = 0U, .cycle = true},
    }};
    finalizedPrimaryMasksTexture_ = inactiveFlowTexture;
    finalizedSecondaryMasksTexture_ = inactiveMaterialTexture;
    finalizedWaterSurfaceTexture_ = inactiveElevationTexture;
    finalizedTertiaryMasksTexture_ = inactiveExtendedTexture;
    MesoMaskFinalizeUniforms uniforms = packMaskFinalizeUniforms(recipe, hasExternalSeed);
    if (recipe.hydraulicErosionAndAlluvial.weight > 0.0F) {
        uniforms.gridDimensionRegimeSeedAndFlags.w |= 8U;
    }
    if (hasExtendedState) {
        uniforms.gridDimensionRegimeSeedAndFlags.w |= 16U;
    }
    if (writeLegacyMacroMasks) {
        uniforms.gridDimensionRegimeSeedAndFlags.w |= 32U;
    }
    return dispatchMesoEvolutionComputePass(commandBuffer, maskFinalizePipeline_, samplers, outputs, uniforms,
                                            fineGroups8);
}

} // namespace derivean::terrain::meso_evolution
