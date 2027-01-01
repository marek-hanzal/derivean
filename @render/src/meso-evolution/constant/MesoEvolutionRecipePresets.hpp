#pragma once

#include "meso-evolution/constant/MesoEvolutionExtendedPresets.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

#include <cstdint>

namespace derivean::render::meso_evolution {

// Preserved external-seed relief sculpture recipes (Regimes 0..3): route directly through the shared two-level
// hydraulic+thermal pipeline with tectonic/stratigraphy/glacial/aeolian/coastal weights at 0.0F (zero extra passes).

[[nodiscard]] inline MesoEvolutionRecipe buildDendriticCrestEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.seedSalt = 67100U;
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 1.0F,
        .coarseIterationCount = 64U,
        .fineIterationCount = 15U,
        .preserveExistingRegimeMode = mesoHydraulicModeDendriticCrest,
    };
    recipe.thermalTalus = {.weight = 1.0F, .iterationCount = 0U};
    return recipe;
}

[[nodiscard]] inline MesoEvolutionRecipe buildDiffusiveUplandEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.seedSalt = 67101U;
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 1.0F,
        .coarseIterationCount = 64U,
        .fineIterationCount = 15U,
        .preserveExistingRegimeMode = mesoHydraulicModeDiffusiveUpland,
    };
    recipe.thermalTalus = {.weight = 1.0F, .iterationCount = 0U};
    return recipe;
}

[[nodiscard]] inline MesoEvolutionRecipe buildSteppedBlockEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.seedSalt = 67102U;
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 1.0F,
        .coarseIterationCount = 64U,
        .fineIterationCount = 15U,
        .preserveExistingRegimeMode = mesoHydraulicModeSteppedBlock,
    };
    recipe.thermalTalus = {.weight = 1.0F, .iterationCount = 0U};
    return recipe;
}

[[nodiscard]] inline MesoEvolutionRecipe buildConcentricRimConeEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.seedSalt = 68203U;
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 1.0F,
        .coarseIterationCount = 64U,
        .fineIterationCount = 15U,
        .preserveExistingRegimeMode = mesoHydraulicModeConcentricRimCone,
    };
    recipe.thermalTalus = {.weight = 1.0F, .iterationCount = 0U};
    return recipe;
}

// Pure-recipe planetary surface Preset 4: Broad sinuous terraced alluvial basin with dendritic tributary flanks,
// wide meandering floodplain, natural levees, and multi-distributary alluvial delta entering a flat standing-water
// receiving basin. Driven 100% by MesoEvolutionRecipe (zero analytical massif seed).
[[nodiscard]] inline MesoEvolutionRecipe buildAlluvialBasinEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68304U;
    recipe.standingWaterDatumMeters = 116.0F;
    recipe.channelWaterGradeSlope = 0.0068F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 128.0F,
        .regionalSlopeEast = 0.0012F,
        .regionalSlopeSouth = -0.0120F,
        .upliftAmplitudeMeters = 250.0F,
        .basinTroughDepthMeters = 210.0F,
        .faultThrowMeters = 38.0F,
        .faultAzimuthRadians = 0.26F,
        .faultCurveAmplitudeMeters = 520.0F,
        .blockTiltDifferential = 0.0038F,
        .axialTroughChannelWidthMeters = 1950.0F,
        .axialTroughMeanderAmplitudeMeters = 1150.0F,
        .shelfTransitionNorthSouthMeters = 1050.0F,
        .shelfDropDepthMeters = 48.0F,
        .lateralPromontoryModulationMeters = 0.0F,
        .upwindEscarpmentHeightMeters = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.44F,
        .strataContrast = 0.34F,
        .strataThicknessMeters = 48.0F,
        .dipEastTangent = 0.048F,
        .dipSouthTangent = 0.028F,
        .lateralVariationAmplitude = 0.20F,
        .caprockThresholdElevationMeters = 295.0F,
        .lateralBandWaveNumber = 0.00055F,
        .basinFloorSofteningWeight = 0.80F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 1.0F,
        .coarseIterationCount = 64U,
        .fineIterationCount = 15U,
        .rainfallRate = 0.235F,
        .incisionCoefficient = 2.85F,
        .transportCapacityCoefficient = 3.80F,
        .alluvialDepositionRate = 0.48F,
        .valleyFlatteningFactor = 0.80F,
        .channelBaseLevelMeters = 116.0F,
        .maximumStepErosionMeters = 2.85F,
        .erosionSlopeGateLow = 0.032F,
        .erosionSlopeGateHigh = 0.20F,
        .fineHeightScale = 0.24F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.thermalTalus = {
        .weight = 0.78F,
        .iterationCount = 5U,
        .reposeSlopeTangent = 0.58F,
        .diffusionRate = 0.020F,
        .competentRockSlopeThreshold = 1.35F,
        .screeDepositionGain = 0.40F,
    };
    return recipe;
}

// Pure-recipe planetary surface Preset 5: Stratified tilted coastal tableland dropping into a flat standing-water
// shelf with resistant wave-cut headlands, sheer stratified cliffs, detached stacks, flat abrasion platforms,
// recessed crescentic sandy embayments, curved longshore spits, and wind-sculpted back-beach dune ridges.
[[nodiscard]] inline MesoEvolutionRecipe buildCoastalAbrasionEmbaymentEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68305U;
    recipe.standingWaterDatumMeters = 142.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 228.0F,
        .regionalSlopeEast = -0.0020F,
        .regionalSlopeSouth = -0.0240F,
        .upliftAmplitudeMeters = 135.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 28.0F,
        .faultAzimuthRadians = -0.22F,
        .faultCurveAmplitudeMeters = 460.0F,
        .blockTiltDifferential = 0.0028F,
        .axialTroughChannelWidthMeters = 0.0F,
        .axialTroughMeanderAmplitudeMeters = 0.0F,
        .shelfTransitionNorthSouthMeters = -180.0F,
        .shelfDropDepthMeters = 128.0F,
        .lateralPromontoryModulationMeters = 2150.0F,
        .upwindEscarpmentHeightMeters = 0.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.56F,
        .strataContrast = 0.44F,
        .strataThicknessMeters = 34.0F,
        .dipEastTangent = 0.055F,
        .dipSouthTangent = -0.020F,
        .lateralVariationAmplitude = 0.52F,
        .caprockThresholdElevationMeters = 250.0F,
        .lateralBandWaveNumber = 0.00062F,
        .basinFloorSofteningWeight = 0.0F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.72F,
        .coarseIterationCount = 44U,
        .fineIterationCount = 11U,
        .rainfallRate = 0.165F,
        .incisionCoefficient = 1.95F,
        .transportCapacityCoefficient = 2.85F,
        .alluvialDepositionRate = 0.40F,
        .valleyFlatteningFactor = 0.30F,
        .channelBaseLevelMeters = 142.0F,
        .maximumStepErosionMeters = 2.15F,
        .erosionSlopeGateLow = 0.045F,
        .erosionSlopeGateHigh = 0.22F,
        .fineHeightScale = 0.16F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.coastalAbrasionAndDrift = {
        .weight = 1.0F,
        .iterationCount = 24U,
        .waterSurfaceElevationMeters = 142.0F,
        .waveEnergy = 1.0F,
        .waveDirectionEast = -0.24F,
        .waveDirectionSouth = -0.9708F,
        .headlandAbrasionRate = 0.88F,
        .waveCutPlatformDepthMeters = 3.2F,
        .longshoreDriftRate = 0.92F,
        .embaymentBeachWidthMeters = 360.0F,
    };
    recipe.aeolianTransport = {
        .weight = 0.38F,
        .iterationCount = 8U,
        .windDirectionEast = -0.22F,
        .windDirectionSouth = -0.9755F,
        .sandSupplyMeters = 12.0F,
        .saltationTransportRate = 0.48F,
        .duneWavelengthMeters = 220.0F,
        .slipFaceSlopeTangent = 0.58F,
    };
    recipe.thermalTalus = {
        .weight = 0.68F,
        .iterationCount = 4U,
        .reposeSlopeTangent = 0.64F,
        .diffusionRate = 0.014F,
        .competentRockSlopeThreshold = 8.50F,
        .screeDepositionGain = 0.35F,
    };
    return recipe;
}

// Pure-recipe planetary surface Preset 6: Arid deflation basin with wind-scoured upwind stratified bedrock outcrops
// and yardangs feeding sweeping asymmetric barchan & sinuous transverse dune chains with sharp slip-faces and flat
// interdune playa floors. Zero hydraulic pass (weight == 0.0F -> skipped!).
[[nodiscard]] inline MesoEvolutionRecipe buildAeolianSaltationErgEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68306U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 122.0F,
        .regionalSlopeEast = -0.0018F,
        .regionalSlopeSouth = -0.0012F,
        .upliftAmplitudeMeters = 24.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 18.0F,
        .faultAzimuthRadians = 0.62F,
        .faultCurveAmplitudeMeters = 410.0F,
        .blockTiltDifferential = 0.0015F,
        .axialTroughChannelWidthMeters = 0.0F,
        .axialTroughMeanderAmplitudeMeters = 0.0F,
        .shelfTransitionNorthSouthMeters = 0.0F,
        .shelfDropDepthMeters = 0.0F,
        .lateralPromontoryModulationMeters = 0.0F,
        .upwindEscarpmentHeightMeters = 188.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.68F,
        .strataContrast = 0.38F,
        .strataThicknessMeters = 26.0F,
        .dipEastTangent = 0.042F,
        .dipSouthTangent = 0.028F,
        .lateralVariationAmplitude = 0.24F,
        .caprockThresholdElevationMeters = 215.0F,
        .lateralBandWaveNumber = 0.00072F,
        .basinFloorSofteningWeight = 0.0F,
    };
    recipe.aeolianTransport = {
        .weight = 1.0F,
        .iterationCount = 24U,
        .windDirectionEast = 0.848048F,
        .windDirectionSouth = 0.529919F,
        .sandSupplyMeters = 68.0F,
        .saltationTransportRate = 0.88F,
        .duneWavelengthMeters = 680.0F,
        .slipFaceSlopeTangent = 0.63F,
    };
    recipe.thermalTalus = {
        .weight = 0.72F,
        .iterationCount = 5U,
        .reposeSlopeTangent = 0.63F,
        .diffusionRate = 0.012F,
        .competentRockSlopeThreshold = 3.20F,
        .screeDepositionGain = 0.30F,
    };
    return recipe;
}

[[nodiscard]] inline MesoEvolutionRecipe resolveMesoEvolutionRecipePreset(std::uint32_t presetIndex) noexcept {
    switch (presetIndex) {
    case 0U:
        return buildDendriticCrestEvolutionRecipe();
    case 1U:
        return buildDiffusiveUplandEvolutionRecipe();
    case 2U:
        return buildSteppedBlockEvolutionRecipe();
    case 3U:
        return buildConcentricRimConeEvolutionRecipe();
    case 4U:
        return buildAlluvialBasinEvolutionRecipe();
    case 5U:
        return buildCoastalAbrasionEmbaymentEvolutionRecipe();
    case 6U:
        return buildAeolianSaltationErgEvolutionRecipe();
    case 7U:
        return buildEffusiveFissureAndLandslideRecipe();
    case 8U:
        return buildSolubleTowersAndPoljeRecipe();
    case 9U:
        return buildExfoliationDomeAndFrostScarpsRecipe();
    default:
        return buildDendriticCrestEvolutionRecipe();
    }
}

} // namespace derivean::render::meso_evolution
