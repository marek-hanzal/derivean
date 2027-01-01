#pragma once

#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

namespace derivean::render::meso_evolution {

// Preset 7 (macro_effusive_fissure): faulted upland & twin valleys with en-echelon fissure vents, viscous flow
// tongues, downwind tephra drape, and eastern escarpment horseshoe landslide + hummocky avalanche lobe.
[[nodiscard]] inline MesoEvolutionRecipe buildEffusiveFissureAndLandslideRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68407U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 155.0F,
        .regionalSlopeEast = -0.0080F,
        .regionalSlopeSouth = -0.0240F,
        .upliftAmplitudeMeters = 740.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 175.0F,
        .faultAzimuthRadians = 1.24F,
        .faultCurveAmplitudeMeters = 420.0F,
        .blockTiltDifferential = 0.0046F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.56F,
        .strataContrast = 0.30F,
        .strataThicknessMeters = 44.0F,
        .dipEastTangent = 0.048F,
        .dipSouthTangent = 0.028F,
        .lateralVariationAmplitude = 0.24F,
        .caprockThresholdElevationMeters = 420.0F,
        .lateralBandWaveNumber = 0.00060F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.95F,
        .coarseIterationCount = 56U,
        .fineIterationCount = 12U,
        .rainfallRate = 0.185F,
        .incisionCoefficient = 2.65F,
        .transportCapacityCoefficient = 3.40F,
        .alluvialDepositionRate = 0.28F,
        .valleyFlatteningFactor = 0.10F,
        .channelBaseLevelMeters = 52.0F,
        .maximumStepErosionMeters = 2.40F,
        .erosionSlopeGateLow = 0.060F,
        .erosionSlopeGateHigh = 0.25F,
        .fineHeightScale = 0.21F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.effusiveFlowAndTephra = {
        .weight = 1.0F,
        .iterationCount = 260U,
        .primarySourceEastMeters = -1250.0F,
        .primarySourceSouthMeters = -1550.0F,
        .fissureLengthMeters = 1650.0F,
        .fissureAzimuthRadians = 0.16F,
        .effusionVolumeRate = 7.40F,
        .yieldStrengthMeters = 1.65F,
        .coolingSolidificationRate = 0.0032F,
        .tephraFalloutDepthMeters = 36.0F,
        .tephraWindDirectionEast = -0.92F,
        .tephraWindDirectionSouth = -0.39F,
        .tephraDispersionLengthMeters = 2600.0F,
    };
    recipe.massWastingLandslide = {
        .weight = 1.0F,
        .iterationCount = 96U,
        .failureSlopeThresholdTangent = 0.30F,
        .headscarpDropMeters = 185.0F,
        .runoutMobilityFactor = 0.90F,
        .debrisHummockAmplitudeMeters = 28.0F,
        .triggerSeedOffset = 107U,
    };
    recipe.thermalTalus = {
        .weight = 0.78F,
        .iterationCount = 6U,
        .reposeSlopeTangent = 0.72F,
        .diffusionRate = 0.018F,
        .competentRockSlopeThreshold = 1.45F,
        .screeDepositionGain = 0.36F,
    };
    return recipe;
}

// Preset 8 (macro_soluble_towers): carbonate plateau with compound tiankeng & blind dry valleys, sinuous polje
// watercourse, and craggy residual fengcong/fenglin carbonate towers feathering onto an alluvial plain.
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
        .upliftAmplitudeMeters = 395.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = 0.58F,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.72F,
        .strataContrast = 0.18F,
        .strataThicknessMeters = 52.0F,
        .dipEastTangent = 0.028F,
        .dipSouthTangent = 0.015F,
        .lateralVariationAmplitude = 0.14F,
        .caprockThresholdElevationMeters = 290.0F,
        .lateralBandWaveNumber = 0.00048F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.88F,
        .coarseIterationCount = 48U,
        .fineIterationCount = 12U,
        .rainfallRate = 0.175F,
        .incisionCoefficient = 2.40F,
        .transportCapacityCoefficient = 3.20F,
        .alluvialDepositionRate = 0.16F,
        .valleyFlatteningFactor = 0.10F,
        .channelBaseLevelMeters = 102.0F,
        .maximumStepErosionMeters = 2.25F,
        .erosionSlopeGateLow = 0.075F,
        .erosionSlopeGateHigh = 0.28F,
        .fineHeightScale = 0.22F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.karstDissolution = {
        .weight = 1.0F,
        .iterationCount = 38U,
        .solubleHardnessThreshold = 0.46F,
        .fractureSpacingMeters = 920.0F,
        .fractureAzimuthRadians = 0.42F,
        .dissolutionRate = 1.38F,
        .dolineCollapseDepthMeters = 125.0F,
        .towerReliefPreservation = 0.88F,
        .poljeBaseElevationMeters = 122.0F,
    };
    recipe.thermalTalus = {
        .weight = 0.65F,
        .iterationCount = 4U,
        .reposeSlopeTangent = 0.68F,
        .diffusionRate = 0.016F,
        .competentRockSlopeThreshold = 2.80F,
        .screeDepositionGain = 0.36F,
    };
    return recipe;
}

// Preset 9 (macro_exfoliation_dome): glacially sheared crystalline monolith dome with irregular exfoliation slabs,
// open parabolic glacial U-trough, cold periglacial cryoplanation benches/solifluction lobes, and trough rockslide.
[[nodiscard]] inline MesoEvolutionRecipe buildExfoliationDomeAndFrostScarpsRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68409U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 175.0F,
        .regionalSlopeEast = 0.0F,
        .regionalSlopeSouth = 0.0F,
        .upliftAmplitudeMeters = 1040.0F,
        .basinTroughDepthMeters = 225.0F,
        .faultThrowMeters = 52.0F,
        .faultAzimuthRadians = -0.64F,
        .faultCurveAmplitudeMeters = 310.0F,
        .blockTiltDifferential = 0.0018F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.74F,
        .strataContrast = 0.12F,
        .strataThicknessMeters = 85.0F,
        .dipEastTangent = 0.020F,
        .dipSouthTangent = 0.015F,
        .lateralVariationAmplitude = 0.14F,
        .caprockThresholdElevationMeters = 780.0F,
        .lateralBandWaveNumber = 0.00042F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.76F,
        .coarseIterationCount = 44U,
        .fineIterationCount = 10U,
        .rainfallRate = 0.16F,
        .incisionCoefficient = 1.95F,
        .transportCapacityCoefficient = 2.95F,
        .alluvialDepositionRate = 0.30F,
        .valleyFlatteningFactor = 0.26F,
        .channelBaseLevelMeters = 150.0F,
        .maximumStepErosionMeters = 2.00F,
        .erosionSlopeGateLow = 0.08F,
        .erosionSlopeGateHigh = 0.30F,
        .fineHeightScale = 0.19F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.glacialTrough = {
        .weight = 1.0F,
        .iterationCount = 24U,
        .equilibriumElevationMeters = 240.0F,
        .scourStrength = 0.95F,
        .troughWideningFactor = 0.98F,
        .cirqueHeadwallSteepening = 0.85F,
    };
    recipe.freezeThawAndExfoliation = {
        .weight = 1.0F,
        .iterationCount = 14U,
        .freezeElevationMeters = 410.0F,
        .cryogenicScarpStrength = 1.0F,
        .solifluctionLobeStrength = 0.85F,
        .exfoliationSheetingStrength = 1.0F,
        .exfoliationShellSpacingMeters = 124.0F,
        .exfoliationHardnessThreshold = 0.66F,
    };
    recipe.massWastingLandslide = {
        .weight = 0.85F,
        .iterationCount = 72U,
        .failureSlopeThresholdTangent = 0.34F,
        .headscarpDropMeters = 105.0F,
        .runoutMobilityFactor = 0.88F,
        .debrisHummockAmplitudeMeters = 18.0F,
        .triggerSeedOffset = 219U,
    };
    recipe.thermalTalus = {
        .weight = 0.45F,
        .iterationCount = 3U,
        .reposeSlopeTangent = 0.70F,
        .diffusionRate = 0.010F,
        .competentRockSlopeThreshold = 3.50F,
        .screeDepositionGain = 0.30F,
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

} // namespace derivean::render::meso_evolution
