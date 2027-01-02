#pragma once

#include "meso-evolution/fn/MesoEvolutionPipelineHelpers.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

#include <algorithm>
#include <cstdint>

namespace derivean::terrain::meso_evolution {

// Packs std140 uniforms for Operators 8..11 (MesoExtendedOperators.comp.slang).
// Flags encoded into cellSpacingDomainWeightAndFlags.w:
//   bit 0 (1.0): fine-resolution level (gridDimension >= 2048)
//   bit 1 (2.0): prior extendedState texture is initialized (preserve previous channels)
//   bit 2 (4.0): final coarse iteration (solidify remaining mobile flow cleanly)
[[nodiscard]] inline MesoExtendedOperatorUniforms packExtendedOperatorUniforms(
    const MesoEvolutionRecipe& recipe, std::uint32_t passMode, std::uint32_t gridDimension,
    std::uint32_t iterationIndex, std::uint32_t totalCoarseIterations, float activeOperatorWeight,
    bool hasPriorExtendedState, bool isFinalCoarseIteration = false) noexcept {
    const float cellSpacingMeters = computeMesoGridSpacingMeters(recipe.domainSpanMeters, gridDimension);
    float packedFlags = (gridDimension >= mesoEvolutionFineDimension) ? 1.0F : 0.0F;
    if (hasPriorExtendedState) {
        packedFlags += 2.0F;
    }
    if (isFinalCoarseIteration) {
        packedFlags += 4.0F;
    }
    const float safeTotalCoarse = static_cast<float>(std::max(totalCoarseIterations, 1U));
    const float iterationProgress = std::clamp(static_cast<float>(iterationIndex) / safeTotalCoarse, 0.0F, 1.0F);
    return MesoExtendedOperatorUniforms{
        .passModeDimensionIterationAndSeed = {passMode, gridDimension, iterationIndex, recipe.seedSalt},
        .cellSpacingDomainWeightAndFlags = {cellSpacingMeters, std::max(recipe.domainSpanMeters, 100.0F),
                                            std::max(activeOperatorWeight, 0.0F), packedFlags},
        .effusiveSourceAndFissure = {recipe.effusiveFlowAndTephra.primarySourceEastMeters,
                                     recipe.effusiveFlowAndTephra.primarySourceSouthMeters,
                                     std::max(recipe.effusiveFlowAndTephra.fissureLengthMeters, 0.0F),
                                     recipe.effusiveFlowAndTephra.fissureAzimuthRadians},
        .effusiveRheologyAndCooling = {std::max(recipe.effusiveFlowAndTephra.effusionVolumeRate, 0.0F),
                                       std::max(recipe.effusiveFlowAndTephra.yieldStrengthMeters, 0.25F),
                                       std::max(recipe.effusiveFlowAndTephra.coolingSolidificationRate, 0.002F),
                                       iterationProgress},
        .tephraDepthWindAndDispersion = {std::max(recipe.effusiveFlowAndTephra.tephraFalloutDepthMeters, 0.0F),
                                         recipe.effusiveFlowAndTephra.tephraWindDirectionEast,
                                         recipe.effusiveFlowAndTephra.tephraWindDirectionSouth,
                                         std::max(recipe.effusiveFlowAndTephra.tephraDispersionLengthMeters, 120.0F)},
        .karstHardnessAndFractures = {recipe.karstDissolution.solubleHardnessThreshold,
                                      std::max(recipe.karstDissolution.fractureSpacingMeters, 60.0F),
                                      recipe.karstDissolution.fractureAzimuthRadians,
                                      std::max(recipe.karstDissolution.dissolutionRate, 0.0F)},
        .karstDolineTowerAndPolje = {std::max(recipe.karstDissolution.dolineCollapseDepthMeters, 0.0F),
                                     std::clamp(recipe.karstDissolution.towerReliefPreservation, 0.0F, 1.0F),
                                     recipe.karstDissolution.poljeBaseElevationMeters, recipe.standingWaterDatumMeters},
        .landslideThresholdsAndRunout = {std::max(recipe.massWastingLandslide.failureSlopeThresholdTangent, 0.15F),
                                         std::max(recipe.massWastingLandslide.headscarpDropMeters, 0.0F),
                                         std::clamp(recipe.massWastingLandslide.runoutMobilityFactor, 0.05F, 1.0F),
                                         std::max(recipe.massWastingLandslide.debrisHummockAmplitudeMeters, 0.0F)},
        .landslideSeedAndCounts = {recipe.massWastingLandslide.triggerSeedOffset, totalCoarseIterations, 0U, 0U},
        .cryogenicElevationAndStrengths = {recipe.freezeThawAndExfoliation.freezeElevationMeters,
                                           std::max(recipe.freezeThawAndExfoliation.cryogenicScarpStrength, 0.0F),
                                           std::max(recipe.freezeThawAndExfoliation.solifluctionLobeStrength, 0.0F),
                                           0.0F},
        .exfoliationStrengthSpacingAndHardness =
            {std::max(recipe.freezeThawAndExfoliation.exfoliationSheetingStrength, 0.0F),
             std::max(recipe.freezeThawAndExfoliation.exfoliationShellSpacingMeters, 8.0F),
             recipe.freezeThawAndExfoliation.exfoliationHardnessThreshold, 0.0F},
        .worldOriginAndPlanetaryFlags = packMesoWorldOriginAndPlanetaryFlags(recipe),
        .planetaryExtendedModulators = {recipe.usePerCellOperatorWeightMaps ? 1.0F : 0.0F, recipe.solubleTowerFactor,
                                        recipe.moraineKettleFactor, recipe.faultGorgeScale},
    };
}

} // namespace derivean::terrain::meso_evolution
