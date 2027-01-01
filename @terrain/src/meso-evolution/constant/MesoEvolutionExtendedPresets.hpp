#pragma once

#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

namespace derivean::terrain::meso_evolution {

// Preset 7 (macro_effusive_fissure): calm gently-tilted plateau with irregular broken terrace blocks, ONE staggered
// eruptive rift fracture feeding smooth-sculpted convex macro flow tongues + tephra drape, and eastern escarpment
// horseshoe landslide with clean broad-hummock avalanche lobe (ZERO fingerprint aliasing, ZERO folded crest crease!).
[[nodiscard]] inline MesoEvolutionRecipe buildEffusiveFissureAndLandslideRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68407U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 335.0F,
        .regionalSlopeEast = -0.0065F,
        .regionalSlopeSouth = -0.0220F,
        .upliftAmplitudeMeters = 640.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = 1.24F,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.62F,
        .strataContrast = 0.08F,
        .strataThicknessMeters = 78.0F,
        .dipEastTangent = 0.022F,
        .dipSouthTangent = 0.014F,
        .lateralVariationAmplitude = 0.14F,
        .caprockThresholdElevationMeters = 460.0F,
        .lateralBandWaveNumber = 0.00045F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.82F,
        .coarseIterationCount = 28U,
        .fineIterationCount = 12U,
        .rainfallRate = 0.165F,
        .incisionCoefficient = 2.05F,
        .transportCapacityCoefficient = 3.15F,
        .alluvialDepositionRate = 0.30F,
        .valleyFlatteningFactor = 0.14F,
        .channelBaseLevelMeters = 120.0F,
        .maximumStepErosionMeters = 1.55F,
        .erosionSlopeGateLow = 0.100F,
        .erosionSlopeGateHigh = 0.34F,
        .fineHeightScale = 0.18F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.effusiveFlowAndTephra = {
        .weight = 1.0F,
        .iterationCount = 260U,
        .primarySourceEastMeters = -1180.0F,
        .primarySourceSouthMeters = -1520.0F,
        .fissureLengthMeters = 1850.0F,
        .fissureAzimuthRadians = 0.24F,
        .effusionVolumeRate = 5.10F,
        .yieldStrengthMeters = 1.55F,
        .coolingSolidificationRate = 0.0030F,
        .tephraFalloutDepthMeters = 32.0F,
        .tephraWindDirectionEast = -0.92F,
        .tephraWindDirectionSouth = -0.39F,
        .tephraDispersionLengthMeters = 2600.0F,
    };
    recipe.massWastingLandslide = {
        .weight = 1.0F,
        .iterationCount = 96U,
        .failureSlopeThresholdTangent = 0.28F,
        .headscarpDropMeters = 175.0F,
        .runoutMobilityFactor = 0.90F,
        .debrisHummockAmplitudeMeters = 24.0F,
        .triggerSeedOffset = 107U,
    };
    recipe.thermalTalus = {
        .weight = 0.65F,
        .iterationCount = 4U,
        .reposeSlopeTangent = 0.72F,
        .diffusionRate = 0.014F,
        .competentRockSlopeThreshold = 1.65F,
        .screeDepositionGain = 0.34F,
    };
    return recipe;
}

// Preset 8 (macro_soluble_towers): preserved elevated western limestone plateau with 5 varied-scale collapse sinkholes
// & dry blind valleys, wide silky-flat alluviated valley floor with organic variable-width watercourse & braided gravel
// bars, and 32..40 distinct standalone & 2-peak clustered Guilin fenglin sugarloaf towers (zero organ-pipe aliasing!).
[[nodiscard]] inline MesoEvolutionRecipe buildSolubleTowersAndPoljeRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68408U;
    recipe.standingWaterDatumMeters = 116.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 128.0F,
        .regionalSlopeEast = 0.0F,
        .regionalSlopeSouth = 0.0F,
        .upliftAmplitudeMeters = 365.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = 0.58F,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.78F,
        .strataContrast = 0.12F,
        .strataThicknessMeters = 64.0F,
        .dipEastTangent = 0.018F,
        .dipSouthTangent = 0.010F,
        .lateralVariationAmplitude = 0.10F,
        .caprockThresholdElevationMeters = 300.0F,
        .lateralBandWaveNumber = 0.00044F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.65F,
        .coarseIterationCount = 24U,
        .fineIterationCount = 6U,
        .rainfallRate = 0.155F,
        .incisionCoefficient = 1.55F,
        .transportCapacityCoefficient = 2.85F,
        .alluvialDepositionRate = 0.16F,
        .valleyFlatteningFactor = 0.10F,
        .channelBaseLevelMeters = 114.0F,
        .maximumStepErosionMeters = 1.65F,
        .erosionSlopeGateLow = 0.085F,
        .erosionSlopeGateHigh = 0.30F,
        .fineHeightScale = 0.18F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.karstDissolution = {
        .weight = 1.0F,
        .iterationCount = 28U,
        .solubleHardnessThreshold = 0.46F,
        .fractureSpacingMeters = 920.0F,
        .fractureAzimuthRadians = 0.42F,
        .dissolutionRate = 1.15F,
        .dolineCollapseDepthMeters = 132.0F,
        .towerReliefPreservation = 0.94F,
        .poljeBaseElevationMeters = 122.0F,
    };
    recipe.thermalTalus = {
        .weight = 0.38F,
        .iterationCount = 2U,
        .reposeSlopeTangent = 0.72F,
        .diffusionRate = 0.008F,
        .competentRockSlopeThreshold = 3.20F,
        .screeDepositionGain = 0.32F,
    };
    return recipe;
}

// Preset 9 (macro_exfoliation_dome): towering 800+ m smoothly vaulted granite monolith dome (Half Dome / Uluru scale!)
// with ONE dramatic ~76 deg cleaved sheer cliff face + concave rockfall talus apron plunging into a deep parabolic
// glacial U-trough, 4 large smooth overlapping curved exfoliation arch shells, and subtle distant frost-scarp benches.
[[nodiscard]] inline MesoEvolutionRecipe buildExfoliationDomeAndFrostScarpsRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68409U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 135.0F,
        .regionalSlopeEast = 0.0F,
        .regionalSlopeSouth = 0.0F,
        .upliftAmplitudeMeters = 960.0F,
        .basinTroughDepthMeters = 160.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = -0.64F,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.76F,
        .strataContrast = 0.08F,
        .strataThicknessMeters = 96.0F,
        .dipEastTangent = 0.015F,
        .dipSouthTangent = 0.012F,
        .lateralVariationAmplitude = 0.10F,
        .caprockThresholdElevationMeters = 780.0F,
        .lateralBandWaveNumber = 0.00038F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.38F,
        .coarseIterationCount = 16U,
        .fineIterationCount = 4U,
        .rainfallRate = 0.130F,
        .incisionCoefficient = 1.15F,
        .transportCapacityCoefficient = 2.50F,
        .alluvialDepositionRate = 0.26F,
        .valleyFlatteningFactor = 0.22F,
        .channelBaseLevelMeters = 128.0F,
        .maximumStepErosionMeters = 1.25F,
        .erosionSlopeGateLow = 0.12F,
        .erosionSlopeGateHigh = 0.34F,
        .fineHeightScale = 0.14F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.glacialTrough = {
        .weight = 0.0F,
        .iterationCount = 0U,
        .equilibriumElevationMeters = 220.0F,
        .scourStrength = 0.0F,
        .troughWideningFactor = 0.0F,
        .cirqueHeadwallSteepening = 0.0F,
    };
    recipe.freezeThawAndExfoliation = {
        .weight = 1.0F,
        .iterationCount = 12U,
        .freezeElevationMeters = 330.0F,
        .cryogenicScarpStrength = 0.85F,
        .solifluctionLobeStrength = 0.0F,
        .exfoliationSheetingStrength = 1.0F,
        .exfoliationShellSpacingMeters = 140.0F,
        .exfoliationHardnessThreshold = 0.78F,
    };
    recipe.massWastingLandslide = {
        .weight = 0.0F,
        .iterationCount = 0U,
        .failureSlopeThresholdTangent = 0.40F,
        .headscarpDropMeters = 0.0F,
        .runoutMobilityFactor = 0.85F,
        .debrisHummockAmplitudeMeters = 0.0F,
        .triggerSeedOffset = 219U,
    };
    recipe.thermalTalus = {
        .weight = 0.35F,
        .iterationCount = 2U,
        .reposeSlopeTangent = 0.64F,
        .diffusionRate = 0.006F,
        .competentRockSlopeThreshold = 5.20F,
        .screeDepositionGain = 0.32F,
    };
    return recipe;
}

// Preset 10 (macro_alpine_fault_gorge): asymmetric twin jagged high-relief peak massifs bisected through a high
// bridging saddle by a deep diagonal tectonic fault V-gorge, plus a monumental rockslide (Operator 10) carving a
// curved horseshoe headscarp high on the steep peak wall and dumping a chaotic hummocky debris lobe across the gorge.
[[nodiscard]] inline MesoEvolutionRecipe buildFaultGorgeAndLandslideRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 69010U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 72.0F,
        .regionalSlopeEast = 0.0F,
        .regionalSlopeSouth = 0.0F,
        .upliftAmplitudeMeters = 1480.0F,
        .basinTroughDepthMeters = 720.0F,
        .faultThrowMeters = 62.0F,
        .faultAzimuthRadians = 1.44F,
        .faultCurveAmplitudeMeters = 260.0F,
        .blockTiltDifferential = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.54F,
        .strataContrast = 0.24F,
        .strataThicknessMeters = 62.0F,
        .dipEastTangent = 0.095F,
        .dipSouthTangent = 0.045F,
        .lateralVariationAmplitude = 0.22F,
        .caprockThresholdElevationMeters = 960.0F,
        .lateralBandWaveNumber = 0.00052F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 1.0F,
        .coarseIterationCount = 64U,
        .fineIterationCount = 15U,
        .rainfallRate = 0.175F,
        .incisionCoefficient = 2.45F,
        .transportCapacityCoefficient = 3.55F,
        .alluvialDepositionRate = 0.28F,
        .valleyFlatteningFactor = 0.08F,
        .channelBaseLevelMeters = 52.0F,
        .maximumStepErosionMeters = 2.85F,
        .erosionSlopeGateLow = 0.10F,
        .erosionSlopeGateHigh = 0.30F,
        .fineHeightScale = 0.20F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.massWastingLandslide = {
        .weight = 1.0F,
        .iterationCount = 140U,
        .failureSlopeThresholdTangent = 0.36F,
        .headscarpDropMeters = 260.0F,
        .runoutMobilityFactor = 0.96F,
        .debrisHummockAmplitudeMeters = 42.0F,
        .triggerSeedOffset = 690U,
    };
    recipe.thermalTalus = {
        .weight = 0.62F,
        .iterationCount = 4U,
        .reposeSlopeTangent = 0.72F,
        .diffusionRate = 0.014F,
        .competentRockSlopeThreshold = 1.75F,
        .screeDepositionGain = 0.34F,
    };
    return recipe;
}

// Preset 11 (macro_rolling_foothills): natural undulating gentle-to-moderate rolling foothills (~160-560 m relief)
// with softly rounded pastoral hills and broad winding valleys in foreground/midground, transitioning progressively
// into steeper rising upland ridges along the far northern horizon.
[[nodiscard]] inline MesoEvolutionRecipe buildRollingFoothillsRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 69011U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 118.0F,
        .regionalSlopeEast = 0.0022F,
        .regionalSlopeSouth = -0.0280F,
        .upliftAmplitudeMeters = 370.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = 0.0F,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.44F,
        .strataContrast = 0.14F,
        .strataThicknessMeters = 68.0F,
        .dipEastTangent = 0.025F,
        .dipSouthTangent = 0.032F,
        .lateralVariationAmplitude = 0.12F,
        .caprockThresholdElevationMeters = 580.0F,
        .lateralBandWaveNumber = 0.00044F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.86F,
        .coarseIterationCount = 48U,
        .fineIterationCount = 10U,
        .rainfallRate = 0.155F,
        .incisionCoefficient = 1.50F,
        .transportCapacityCoefficient = 2.65F,
        .alluvialDepositionRate = 0.44F,
        .valleyFlatteningFactor = 0.34F,
        .channelBaseLevelMeters = 96.0F,
        .maximumStepErosionMeters = 1.65F,
        .erosionSlopeGateLow = 0.065F,
        .erosionSlopeGateHigh = 0.24F,
        .fineHeightScale = 0.17F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.thermalTalus = {
        .weight = 0.85F,
        .iterationCount = 8U,
        .reposeSlopeTangent = 0.44F,
        .diffusionRate = 0.030F,
        .competentRockSlopeThreshold = 1.15F,
        .screeDepositionGain = 0.32F,
    };
    return recipe;
}

} // namespace derivean::terrain::meso_evolution
