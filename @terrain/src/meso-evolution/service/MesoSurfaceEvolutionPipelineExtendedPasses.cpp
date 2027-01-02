// Cohesive pass-recording implementation (352 lines) for Operators 8..11 of MesoSurfaceEvolutionPipeline; kept
// together because all 4 extended operators share one coarse/fine ping-pong resource lifecycle and binding contract:
// - Operator 8: EffusiveFlowAndTephraPass (cellular Bingham-plastic flow + downwind exponential tephra)
// - Operator 9: KarstDissolutionPass (organic polygonal cockpit dissolution, residual towers, dolines, polje)
// - Operator 10: MassWastingLandslidePass (threshold-slope detachment + conserved debris runout + hummocks)
// - Operator 11: FreezeThawAndExfoliationPass (cryoplanation scarps, solifluction lobes, exfoliation sheeting)
#include "meso-evolution/service/MesoSurfaceEvolutionPipeline.hpp"

#include "meso-evolution/fn/MesoExtendedOperatorHelpers.hpp"

#include <algorithm>
#include <array>

namespace derivean::terrain::meso_evolution {
namespace {

[[nodiscard]] std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> buildExtendedFineOutputs(
    SDL_GPUTexture* elevationTexture, SDL_GPUTexture* materialTexture, SDL_GPUTexture* extendedStateTexture,
    SDL_GPUTexture* dummyStorageTexture, bool cycleOutputs) noexcept {
    return {{
        {.texture = elevationTexture, .mip_level = 0U, .layer = 0U, .cycle = cycleOutputs},
        {.texture = materialTexture, .mip_level = 0U, .layer = 0U, .cycle = cycleOutputs},
        {.texture = extendedStateTexture, .mip_level = 0U, .layer = 0U, .cycle = cycleOutputs},
        {.texture = dummyStorageTexture, .mip_level = 0U, .layer = 0U, .cycle = false},
    }};
}

} // namespace

bool MesoSurfaceEvolutionPipeline::recordExtendedDownsamplePass(SDL_GPUCommandBuffer* commandBuffer,
                                                                const MesoEvolutionRecipe& recipe,
                                                                float activeOperatorWeight, bool activeElevationIsB,
                                                                bool activeMaterialIsB, bool activeExtendedStateIsB,
                                                                bool hasExtendedState) {
    constexpr std::uint32_t coarseGroups = mesoEvolutionCoarseDimension / 16U;
    SDL_GPUTexture* baseFineElevation = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_;
    SDL_GPUTexture* baseFineMaterial = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
    SDL_GPUTexture* baseFineExtended =
        hasExtendedState ? (activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_)
                         : dummySampledRgba16fTexture_;

    const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
        {.texture = baseFineElevation, .sampler = nearestClampSampler_},
        {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
        {.texture = baseFineExtended, .sampler = nearestClampSampler_},
        {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
        {.texture = baseFineElevation, .sampler = nearestClampSampler_},
        {.texture = baseFineElevation, .sampler = nearestClampSampler_},
        {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
        {.texture = baseFineExtended, .sampler = nearestClampSampler_},
    }};
    const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> outputs{{
        {.texture = elevationCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = surfaceMaterialCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = extendedStateCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
        {.texture = transientFlowCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = true},
    }};
    const MesoExtendedOperatorUniforms uniforms = packExtendedOperatorUniforms(
        recipe, 0U, mesoEvolutionCoarseDimension, 0U, 1U, activeOperatorWeight, hasExtendedState, false);
    if (!dispatchMesoEvolutionComputePass(commandBuffer, extendedOperatorsPipeline_, samplers, outputs, uniforms,
                                          coarseGroups)) {
        return false;
    }
    return copyTexture2D(commandBuffer, elevationCoarseTextureA_, baseElevationCoarseTexture_,
                         mesoEvolutionCoarseDimension, true);
}

bool MesoSurfaceEvolutionPipeline::recordExtendedCoarseLoop(SDL_GPUCommandBuffer* commandBuffer,
                                                            const MesoEvolutionRecipe& recipe, std::uint32_t passMode,
                                                            std::uint32_t iterationCount, float activeOperatorWeight,
                                                            bool hasExtendedState, bool& coarseIsB,
                                                            bool activeMaterialIsB, bool activeExtendedStateIsB) {
    constexpr std::uint32_t coarseGroups = mesoEvolutionCoarseDimension / 16U;
    SDL_GPUTexture* baseFineMaterial = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
    SDL_GPUTexture* baseFineExtended =
        hasExtendedState ? (activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_)
                         : dummySampledRgba16fTexture_;

    for (std::uint32_t iterationIndex = 0U; iterationIndex < iterationCount; ++iterationIndex) {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = coarseIsB ? elevationCoarseTextureB_ : elevationCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureB_ : surfaceMaterialCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? extendedStateCoarseTextureB_ : extendedStateCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? transientFlowCoarseTextureB_ : transientFlowCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = baseFineExtended, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> outputs{{
            {.texture = coarseIsB ? elevationCoarseTextureA_ : elevationCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureA_ : surfaceMaterialCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = coarseIsB ? extendedStateCoarseTextureA_ : extendedStateCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
            {.texture = coarseIsB ? transientFlowCoarseTextureA_ : transientFlowCoarseTextureB_,
             .mip_level = 0U,
             .layer = 0U,
             .cycle = false},
        }};
        const bool isFinalStep = (iterationIndex + 1U == iterationCount);
        const MesoExtendedOperatorUniforms uniforms =
            packExtendedOperatorUniforms(recipe, passMode, mesoEvolutionCoarseDimension, iterationIndex, iterationCount,
                                         activeOperatorWeight, hasExtendedState, isFinalStep);
        if (!dispatchMesoEvolutionComputePass(commandBuffer, extendedOperatorsPipeline_, samplers, outputs, uniforms,
                                              coarseGroups)) {
            return false;
        }
        coarseIsB = !coarseIsB;
    }
    return true;
}

bool MesoSurfaceEvolutionPipeline::recordExtendedFineUpsampleAndPolish(
    SDL_GPUCommandBuffer* commandBuffer, const MesoEvolutionRecipe& recipe, std::uint32_t upsampleMode,
    std::uint32_t finePolishMode, std::uint32_t fineIterationCount, float activeOperatorWeight, bool coarseIsB,
    bool& activeElevationIsB, bool& activeMaterialIsB, bool& activeExtendedStateIsB, bool& hasExtendedState) {
    constexpr std::uint32_t fineGroups = mesoEvolutionFineDimension / 16U;
    SDL_GPUTexture* baseFineElevation = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_;
    SDL_GPUTexture* baseFineMaterial = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
    SDL_GPUTexture* baseFineExtended =
        hasExtendedState ? (activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_)
                         : dummySampledRgba16fTexture_;
    SDL_GPUTexture* coarseTransientTexture = coarseIsB ? transientFlowCoarseTextureB_ : transientFlowCoarseTextureA_;

    // 1. Coarse -> Fine 2048x2048 C2 bicubic delta upsample + operator-specific fine projection.
    {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = coarseIsB ? elevationCoarseTextureB_ : elevationCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? surfaceMaterialCoarseTextureB_ : surfaceMaterialCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseIsB ? extendedStateCoarseTextureB_ : extendedStateCoarseTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseTransientTexture, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseFineElevation, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = baseFineExtended, .sampler = nearestClampSampler_},
        }};
        const auto outputs =
            buildExtendedFineOutputs(activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
                                     activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
                                     activeExtendedStateIsB ? extendedStateFineTextureA_ : extendedStateFineTextureB_,
                                     dummyStorageRgba16fTexture_, true);
        const MesoExtendedOperatorUniforms uniforms = packExtendedOperatorUniforms(
            recipe, upsampleMode, mesoEvolutionFineDimension, 0U, 1U, activeOperatorWeight, hasExtendedState, false);
        if (!dispatchMesoEvolutionComputePass(commandBuffer, extendedOperatorsPipeline_, samplers, outputs, uniforms,
                                              fineGroups)) {
            return false;
        }
        activeElevationIsB = !activeElevationIsB;
        activeMaterialIsB = !activeMaterialIsB;
        activeExtendedStateIsB = !activeExtendedStateIsB;
        hasExtendedState = true;
    }

    // 2. Optional fine 2048x2048 sharpening iterations (karst fluting/doline rims; unused reference slots bind sampled
    // dummy so no ping-pong destination texture is ever aliased as a sampler).
    for (std::uint32_t iterationIndex = 0U; iterationIndex < fineIterationCount; ++iterationIndex) {
        const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
            {.texture = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_,
             .sampler = nearestClampSampler_},
            {.texture = coarseTransientTexture, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
        }};
        const auto outputs =
            buildExtendedFineOutputs(activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
                                     activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
                                     activeExtendedStateIsB ? extendedStateFineTextureA_ : extendedStateFineTextureB_,
                                     dummyStorageRgba16fTexture_, false);
        const MesoExtendedOperatorUniforms uniforms =
            packExtendedOperatorUniforms(recipe, finePolishMode, mesoEvolutionFineDimension, iterationIndex,
                                         fineIterationCount, activeOperatorWeight, true, false);
        if (!dispatchMesoEvolutionComputePass(commandBuffer, extendedOperatorsPipeline_, samplers, outputs, uniforms,
                                              fineGroups)) {
            return false;
        }
        activeElevationIsB = !activeElevationIsB;
        activeMaterialIsB = !activeMaterialIsB;
        activeExtendedStateIsB = !activeExtendedStateIsB;
    }
    return true;
}

bool MesoSurfaceEvolutionPipeline::recordEffusiveAndTephraPass(SDL_GPUCommandBuffer* commandBuffer,
                                                               const MesoEvolutionRecipe& recipe,
                                                               bool& activeElevationIsB, bool& activeMaterialIsB,
                                                               bool& activeExtendedStateIsB, bool& hasExtendedState) {
    const float weight = recipe.effusiveFlowAndTephra.weight;
    if (!recordExtendedDownsamplePass(commandBuffer, recipe, weight, activeElevationIsB, activeMaterialIsB,
                                      activeExtendedStateIsB, hasExtendedState)) {
        return false;
    }
    bool coarseIsB = false;
    if (!recordExtendedCoarseLoop(commandBuffer, recipe, 1U, recipe.effusiveFlowAndTephra.iterationCount, weight,
                                  hasExtendedState, coarseIsB, activeMaterialIsB, activeExtendedStateIsB)) {
        return false;
    }
    return recordExtendedFineUpsampleAndPolish(commandBuffer, recipe, 2U, 2U, 0U, weight, coarseIsB, activeElevationIsB,
                                               activeMaterialIsB, activeExtendedStateIsB, hasExtendedState);
}

bool MesoSurfaceEvolutionPipeline::recordKarstDissolutionPass(SDL_GPUCommandBuffer* commandBuffer,
                                                              const MesoEvolutionRecipe& recipe,
                                                              bool& activeElevationIsB, bool& activeMaterialIsB,
                                                              bool& activeExtendedStateIsB, bool& hasExtendedState) {
    const float weight = recipe.karstDissolution.weight;
    if (!recordExtendedDownsamplePass(commandBuffer, recipe, weight, activeElevationIsB, activeMaterialIsB,
                                      activeExtendedStateIsB, hasExtendedState)) {
        return false;
    }
    bool coarseIsB = false;
    if (!recordExtendedCoarseLoop(commandBuffer, recipe, 3U, recipe.karstDissolution.iterationCount, weight,
                                  hasExtendedState, coarseIsB, activeMaterialIsB, activeExtendedStateIsB)) {
        return false;
    }
    const std::uint32_t fineSteps = std::min(recipe.karstDissolution.iterationCount, 5U);
    return recordExtendedFineUpsampleAndPolish(commandBuffer, recipe, 8U, 3U, fineSteps, weight, coarseIsB,
                                               activeElevationIsB, activeMaterialIsB, activeExtendedStateIsB,
                                               hasExtendedState);
}

bool MesoSurfaceEvolutionPipeline::recordMassWastingLandslidePass(SDL_GPUCommandBuffer* commandBuffer,
                                                                  const MesoEvolutionRecipe& recipe,
                                                                  bool& activeElevationIsB, bool& activeMaterialIsB,
                                                                  bool& activeExtendedStateIsB,
                                                                  bool& hasExtendedState) {
    const float weight = recipe.massWastingLandslide.weight;
    if (!recordExtendedDownsamplePass(commandBuffer, recipe, weight, activeElevationIsB, activeMaterialIsB,
                                      activeExtendedStateIsB, hasExtendedState)) {
        return false;
    }
    bool coarseIsB = false;
    // Pass 10a-0 (Mode 9, non-planetary only): 1 single workgroup evaluates the 192 global sector candidates once and
    // stores the 3 winners into transientFlowCoarseTextureA_ (eliminates 1,024x redundant search across workgroups!).
    if (!recipe.preserveSignedPlanetarySeed) {
        SDL_GPUTexture* baseFineMaterial =
            activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
        SDL_GPUTexture* baseFineExtended =
            hasExtendedState ? (activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_)
                             : dummySampledRgba16fTexture_;
        const std::array<SDL_GPUTextureSamplerBinding, 8U> searchSamplers{{
            {.texture = elevationCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = surfaceMaterialCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = extendedStateCoarseTextureA_, .sampler = nearestClampSampler_},
            {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
            {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
            {.texture = baseFineExtended, .sampler = nearestClampSampler_},
        }};
        const std::array<SDL_GPUStorageTextureReadWriteBinding, 4U> searchOutputs{{
            {.texture = elevationCoarseTextureB_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = surfaceMaterialCoarseTextureB_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = extendedStateCoarseTextureB_, .mip_level = 0U, .layer = 0U, .cycle = false},
            {.texture = transientFlowCoarseTextureA_, .mip_level = 0U, .layer = 0U, .cycle = false},
        }};
        const MesoExtendedOperatorUniforms searchUniforms = packExtendedOperatorUniforms(
            recipe, 9U, mesoEvolutionCoarseDimension, 0U, 1U, weight, hasExtendedState, false);
        if (!dispatchMesoEvolutionComputePass(commandBuffer, extendedOperatorsPipeline_, searchSamplers, searchOutputs,
                                              searchUniforms, 1U)) {
            return false;
        }
    }
    // Pass 10a (Mode 4): 1 deterministic coarse pass carving crisp arcuate headscarps and injecting conserved excavated
    // volume into transientFlowCoarse.r (mobileDebris).
    if (!recordExtendedCoarseLoop(commandBuffer, recipe, 4U, 1U, weight, hasExtendedState, coarseIsB, activeMaterialIsB,
                                  activeExtendedStateIsB)) {
        return false;
    }
    // Pass 10b (Mode 5): iterative conservative 8-neighbor gravity-driven debris-avalanche runout on 512x512.
    if (!recordExtendedCoarseLoop(commandBuffer, recipe, 5U, recipe.massWastingLandslide.iterationCount, weight,
                                  hasExtendedState, coarseIsB, activeMaterialIsB, activeExtendedStateIsB)) {
        return false;
    }
    // Pass 10c (Mode 6): C2 bicubic delta upsample + fine arcuate crown lip & chaotic hummocky transverse ridges.
    return recordExtendedFineUpsampleAndPolish(commandBuffer, recipe, 6U, 6U, 0U, weight, coarseIsB, activeElevationIsB,
                                               activeMaterialIsB, activeExtendedStateIsB, hasExtendedState);
}

bool MesoSurfaceEvolutionPipeline::recordFreezeThawAndExfoliationPass(SDL_GPUCommandBuffer* commandBuffer,
                                                                      const MesoEvolutionRecipe& recipe,
                                                                      bool& activeElevationIsB, bool& activeMaterialIsB,
                                                                      bool& activeExtendedStateIsB,
                                                                      bool& hasExtendedState) {
    const float weight = recipe.freezeThawAndExfoliation.weight;
    if (!recordExtendedDownsamplePass(commandBuffer, recipe, weight, activeElevationIsB, activeMaterialIsB,
                                      activeExtendedStateIsB, hasExtendedState)) {
        return false;
    }
    bool coarseIsB = false;
    if (!recordExtendedCoarseLoop(commandBuffer, recipe, 7U, recipe.freezeThawAndExfoliation.iterationCount, weight,
                                  hasExtendedState, coarseIsB, activeMaterialIsB, activeExtendedStateIsB)) {
        return false;
    }
    // Single exact 2048x2048 exfoliation/cryoplanation projection pass from active fine baseline -> inactive outputs
    // using the coarse smoothDomeField (zero SRV+UAV aliasing on baseline elevation).
    constexpr std::uint32_t fineGroups = mesoEvolutionFineDimension / 16U;
    SDL_GPUTexture* baseFineElevation = activeElevationIsB ? elevationFineTextureB_ : elevationFineTextureA_;
    SDL_GPUTexture* baseFineMaterial = activeMaterialIsB ? surfaceMaterialFineTextureB_ : surfaceMaterialFineTextureA_;
    SDL_GPUTexture* baseFineExtended =
        hasExtendedState ? (activeExtendedStateIsB ? extendedStateFineTextureB_ : extendedStateFineTextureA_)
                         : dummySampledRgba16fTexture_;
    SDL_GPUTexture* coarseTransientTexture = coarseIsB ? transientFlowCoarseTextureB_ : transientFlowCoarseTextureA_;
    const std::array<SDL_GPUTextureSamplerBinding, 8U> samplers{{
        {.texture = baseFineElevation, .sampler = nearestClampSampler_},
        {.texture = baseFineMaterial, .sampler = nearestClampSampler_},
        {.texture = baseFineExtended, .sampler = nearestClampSampler_},
        {.texture = coarseTransientTexture, .sampler = nearestClampSampler_},
        {.texture = baseElevationCoarseTexture_, .sampler = nearestClampSampler_},
        {.texture = baseFineElevation, .sampler = nearestClampSampler_},
        {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
        {.texture = dummySampledRgba16fTexture_, .sampler = nearestClampSampler_},
    }};
    const auto outputs =
        buildExtendedFineOutputs(activeElevationIsB ? elevationFineTextureA_ : elevationFineTextureB_,
                                 activeMaterialIsB ? surfaceMaterialFineTextureA_ : surfaceMaterialFineTextureB_,
                                 activeExtendedStateIsB ? extendedStateFineTextureA_ : extendedStateFineTextureB_,
                                 dummyStorageRgba16fTexture_, true);
    const MesoExtendedOperatorUniforms uniforms =
        packExtendedOperatorUniforms(recipe, 7U, mesoEvolutionFineDimension, 0U, 1U, weight, hasExtendedState, false);
    if (!dispatchMesoEvolutionComputePass(commandBuffer, extendedOperatorsPipeline_, samplers, outputs, uniforms,
                                          fineGroups)) {
        return false;
    }
    activeElevationIsB = !activeElevationIsB;
    activeMaterialIsB = !activeMaterialIsB;
    activeExtendedStateIsB = !activeExtendedStateIsB;
    hasExtendedState = true;
    return true;
}

} // namespace derivean::terrain::meso_evolution
