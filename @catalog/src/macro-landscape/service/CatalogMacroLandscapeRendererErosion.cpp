#include "macro-landscape/service/CatalogMacroLandscapeRenderer.hpp"

#include <array>

namespace derivean::catalog {

bool CatalogMacroLandscapeRenderer::recordErosionPasses(SDL_GPUCommandBuffer* commandBuffer,
                                                        std::uint32_t reliefRegimeIndex) {
    constexpr std::uint32_t coarseGroups = catalogMacroErosionCoarseDimension / 16U;
    constexpr std::uint32_t fineGroups = catalogMacroHeightfieldDimension / 16U;
    constexpr float coarseSpacingMeters =
        catalogMacroDomainSpanMeters / static_cast<float>(catalogMacroErosionCoarseDimension - 1U);
    constexpr float fineSpacingMeters =
        catalogMacroDomainSpanMeters / static_cast<float>(catalogMacroHeightfieldDimension - 1U);

    const auto dispatchErosionStage = [&](const std::array<SDL_GPUTextureSamplerBinding, 4U>& samplers,
                                          const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U>& outputs,
                                          const CatalogMacroErosionUniforms& uniforms,
                                          std::uint32_t workgroupSide) -> bool {
        SDL_GPUComputePass* computePass =
            SDL_BeginGPUComputePass(commandBuffer, outputs.data(), static_cast<Uint32>(outputs.size()), nullptr, 0U);
        if (computePass == nullptr) {
            return false;
        }
        SDL_BindGPUComputePipeline(computePass, erodeHeightfieldPipeline_);
        SDL_BindGPUComputeSamplers(computePass, 0U, samplers.data(), static_cast<Uint32>(samplers.size()));
        SDL_PushGPUComputeUniformData(commandBuffer, 0U, &uniforms, sizeof(uniforms));
        SDL_DispatchGPUCompute(computePass, workgroupSide, workgroupSide, 1U);
        SDL_EndGPUComputePass(computePass);
        return true;
    };

    // 1. Mode 0: Downsample analytical 2048x2048 heightfield & masks to 512x512 initial state.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 4U> samplers{{
            {.texture = elevationCacheTexture_, .sampler = nearestClampSampler_},
            {.texture = erosionFlowCoarseTextureB_, .sampler = nearestClampSampler_},
            {.texture = elevationScratchTexture_, .sampler = nearestClampSampler_},
            {.texture = masksBaseTexture_, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> outputs{{
            {.texture = erosionElevationCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = erosionFlowCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = erosionMasksCoarseTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
        }};
        const CatalogMacroErosionUniforms uniforms{
            .passModeDimensionRegimeAndIteration = {0U, catalogMacroErosionCoarseDimension, reliefRegimeIndex, 0U},
            .cellSpacingAndRateScales = {coarseSpacingMeters, 1.0f, 1.0f, 1.0f},
        };
        if (!dispatchErosionStage(samplers, outputs, uniforms, coarseGroups)) {
            return false;
        }
    }

    // Preserve untouched 512x512 baseline elevation so Stage 2 upsamples strictly the eroded delta.
    {
        SDL_GPUCopyPass* copyPass = SDL_BeginGPUCopyPass(commandBuffer);
        if (copyPass == nullptr) {
            return false;
        }
        const SDL_GPUTextureLocation sourceLocation{
            .texture = erosionElevationCoarseTextureA_, .mip_level = 0U, .layer = 0U, .x = 0U, .y = 0U, .z = 0U};
        const SDL_GPUTextureLocation destinationLocation{
            .texture = erosionBaseElevationCoarseTexture_, .mip_level = 0U, .layer = 0U, .x = 0U, .y = 0U, .z = 0U};
        SDL_CopyGPUTextureToTexture(copyPass, &sourceLocation, &destinationLocation, catalogMacroErosionCoarseDimension,
                                    catalogMacroErosionCoarseDimension, 1U, true);
        SDL_EndGPUCopyPass(copyPass);
    }

    // 2. Mode 1 (Coarse 512x512, 64 even steps -> lands in coarse A): macro-meso branching dendritic drainage & fans.
    static_assert((catalogMacroErosionCoarseIterations & 1U) == 0U);
    for (std::uint32_t iterationIndex = 0U; iterationIndex < catalogMacroErosionCoarseIterations; ++iterationIndex) {
        const bool evenIteration = (iterationIndex & 1U) == 0U;
        SDL_GPUTexture* sourceElevation =
            evenIteration ? erosionElevationCoarseTextureA_ : erosionElevationCoarseTextureB_;
        SDL_GPUTexture* destinationElevation =
            evenIteration ? erosionElevationCoarseTextureB_ : erosionElevationCoarseTextureA_;
        SDL_GPUTexture* sourceFlow = evenIteration ? erosionFlowCoarseTextureA_ : erosionFlowCoarseTextureB_;
        SDL_GPUTexture* destinationFlow = evenIteration ? erosionFlowCoarseTextureB_ : erosionFlowCoarseTextureA_;
        const std::array<SDL_GPUTextureSamplerBinding, 4U> samplers{{
            {.texture = sourceElevation, .sampler = nearestClampSampler_},
            {.texture = sourceFlow, .sampler = nearestClampSampler_},
            {.texture = erosionBaseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = erosionMasksCoarseTexture_, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> outputs{{
            {.texture = destinationElevation, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = destinationFlow, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = erosionDummyMasksTexture_, .mip_level = 0U, .layer = 0U, .cycle = false},
        }};
        const CatalogMacroErosionUniforms uniforms{
            .passModeDimensionRegimeAndIteration = {1U, catalogMacroErosionCoarseDimension, reliefRegimeIndex,
                                                    iterationIndex},
            .cellSpacingAndRateScales = {coarseSpacingMeters, 1.0f, 1.0f, 1.0f},
        };
        if (!dispatchErosionStage(samplers, outputs, uniforms, coarseGroups)) {
            return false;
        }
    }

    // 3. Mode 2: Bicubic delta upsample from 512x512 onto untouched analytical 2048x2048 heightfield -> scratch.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 4U> samplers{{
            {.texture = erosionElevationCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = erosionFlowCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = erosionBaseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = elevationCacheTexture_, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> outputs{{
            {.texture = elevationScratchTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = erosionFlowFineTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
            {.texture = erosionDummyMasksTexture_, .mip_level = 0U, .layer = 0U, .cycle = false},
        }};
        const CatalogMacroErosionUniforms uniforms{
            .passModeDimensionRegimeAndIteration = {2U, catalogMacroHeightfieldDimension, reliefRegimeIndex, 0U},
            .cellSpacingAndRateScales = {fineSpacingMeters, 1.0f, 1.0f, 1.0f},
        };
        if (!dispatchErosionStage(samplers, outputs, uniforms, fineGroups)) {
            return false;
        }
    }

    // 4. Mode 1 (Fine 2048x2048, 15 odd steps starting from scratch -> lands directly in elevationCacheTexture_!).
    static_assert((catalogMacroErosionFineIterations & 1U) == 1U);
    for (std::uint32_t iterationIndex = 0U; iterationIndex < catalogMacroErosionFineIterations; ++iterationIndex) {
        const bool evenIteration = (iterationIndex & 1U) == 0U;
        SDL_GPUTexture* sourceElevation = evenIteration ? elevationScratchTexture_ : elevationCacheTexture_;
        SDL_GPUTexture* destinationElevation = evenIteration ? elevationCacheTexture_ : elevationScratchTexture_;
        SDL_GPUTexture* sourceFlow = evenIteration ? erosionFlowFineTextureA_ : erosionFlowFineTextureB_;
        SDL_GPUTexture* destinationFlow = evenIteration ? erosionFlowFineTextureB_ : erosionFlowFineTextureA_;
        const std::array<SDL_GPUTextureSamplerBinding, 4U> samplers{{
            {.texture = sourceElevation, .sampler = nearestClampSampler_},
            {.texture = sourceFlow, .sampler = nearestClampSampler_},
            {.texture = erosionBaseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = masksBaseTexture_, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> outputs{{
            {.texture = destinationElevation, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = destinationFlow, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = erosionDummyMasksTexture_, .mip_level = 0U, .layer = 0U, .cycle = false},
        }};
        const CatalogMacroErosionUniforms uniforms{
            .passModeDimensionRegimeAndIteration = {1U, catalogMacroHeightfieldDimension, reliefRegimeIndex,
                                                    iterationIndex},
            .cellSpacingAndRateScales = {fineSpacingMeters, 1.0f, 1.0f, 1.0f},
        };
        if (!dispatchErosionStage(samplers, outputs, uniforms, fineGroups)) {
            return false;
        }
    }

    // 5. Mode 3: Finalize eroded rock exposure, structural sharpness, and channel incision into masksCacheTexture_.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 4U> samplers{{
            {.texture = elevationCacheTexture_, .sampler = nearestClampSampler_},
            {.texture = erosionFlowFineTextureB_, .sampler = nearestClampSampler_},
            {.texture = erosionBaseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = masksBaseTexture_, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 3U> outputs{{
            {.texture = erosionElevationCoarseTextureB_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = erosionFlowCoarseTextureB_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = masksCacheTexture_, .mip_level = 0U, .layer = 0U, .cycle = true},
        }};
        const CatalogMacroErosionUniforms uniforms{
            .passModeDimensionRegimeAndIteration = {3U, catalogMacroHeightfieldDimension, reliefRegimeIndex, 0U},
            .cellSpacingAndRateScales = {fineSpacingMeters, 1.0f, 1.0f, 1.0f},
        };
        if (!dispatchErosionStage(samplers, outputs, uniforms, fineGroups)) {
            return false;
        }
    }
    return true;
}

} // namespace derivean::catalog
