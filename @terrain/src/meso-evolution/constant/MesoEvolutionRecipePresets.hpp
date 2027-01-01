#pragma once

#include "meso-evolution/constant/MesoEvolutionExtendedPresets.hpp"
#include "meso-evolution/schema/MesoEvolutionRecipe.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

#include <cstdint>

namespace derivean::terrain::meso_evolution {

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
        .baseHardness = 0.46F,
        .strataContrast = 0.16F,
        .strataThicknessMeters = 56.0F,
        .dipEastTangent = 0.035F,
        .dipSouthTangent = 0.022F,
        .lateralVariationAmplitude = 0.10F,
        .caprockThresholdElevationMeters = 320.0F,
        .lateralBandWaveNumber = 0.00048F,
        .basinFloorSofteningWeight = 0.76F,
    };
    recipe.hydraulicErosionAndAlluvial = {
        .weight = 0.88F,
        .coarseIterationCount = 52U,
        .fineIterationCount = 10U,
        .rainfallRate = 0.200F,
        .incisionCoefficient = 2.00F,
        .transportCapacityCoefficient = 3.35F,
        .alluvialDepositionRate = 0.48F,
        .valleyFlatteningFactor = 0.80F,
        .channelBaseLevelMeters = 116.0F,
        .maximumStepErosionMeters = 2.20F,
        .erosionSlopeGateLow = 0.095F,
        .erosionSlopeGateHigh = 0.28F,
        .fineHeightScale = 0.18F,
        .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
    };
    recipe.thermalTalus = {
        .weight = 0.82F,
        .iterationCount = 6U,
        .reposeSlopeTangent = 0.54F,
        .diffusionRate = 0.024F,
        .competentRockSlopeThreshold = 1.35F,
        .screeDepositionGain = 0.38F,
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
        .weight = 0.90F,
        .coarseIterationCount = 48U,
        .fineIterationCount = 12U,
        .rainfallRate = 0.185F,
        .incisionCoefficient = 2.35F,
        .transportCapacityCoefficient = 3.15F,
        .alluvialDepositionRate = 0.36F,
        .valleyFlatteningFactor = 0.24F,
        .channelBaseLevelMeters = 142.0F,
        .maximumStepErosionMeters = 2.35F,
        .erosionSlopeGateLow = 0.050F,
        .erosionSlopeGateHigh = 0.22F,
        .fineHeightScale = 0.19F,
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
        .waveCutPlatformDepthMeters = 2.8F,
        .longshoreDriftRate = 0.90F,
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
    recipe.massWastingLandslide = {
        .weight = 1.0F,
        .iterationCount = 64U,
        .failureSlopeThresholdTangent = 0.36F,
        .headscarpDropMeters = 108.0F,
        .runoutMobilityFactor = 0.82F,
        .debrisHummockAmplitudeMeters = 18.0F,
        .triggerSeedOffset = 505U,
    };
    recipe.thermalTalus = {
        .weight = 0.52F,
        .iterationCount = 3U,
        .reposeSlopeTangent = 0.68F,
        .diffusionRate = 0.011F,
        .competentRockSlopeThreshold = 9.50F,
        .screeDepositionGain = 0.34F,
    };
    return recipe;
}

// Pure-recipe planetary surface Preset 6: Composite Sahara / Namib megadune field (draa chains with Y-junction
// bifurcations, razor-crisp ~33 deg slip-faces vs ~12 deg windward backs, flat gassi corridors, oblique secondary
// dunes, and an asymmetric upwind stony hamada corner with angular inselbergs trailing smooth sand-shadow tails).
[[nodiscard]] inline MesoEvolutionRecipe buildAeolianSaltationErgEvolutionRecipe() noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = 10000.0F;
    recipe.seedSalt = 68306U;
    recipe.standingWaterDatumMeters = 0.0F;
    recipe.channelWaterGradeSlope = 0.0F;
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = 112.0F,
        .regionalSlopeEast = 0.0014F,
        .regionalSlopeSouth = -0.0008F,
        .upliftAmplitudeMeters = 18.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = 0.62F,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
        .axialTroughChannelWidthMeters = 0.0F,
        .axialTroughMeanderAmplitudeMeters = 0.0F,
        .shelfTransitionNorthSouthMeters = 0.0F,
        .shelfDropDepthMeters = 0.0F,
        .lateralPromontoryModulationMeters = 0.0F,
        .upwindEscarpmentHeightMeters = 12.0F,
    };
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = 0.72F,
        .strataContrast = 0.24F,
        .strataThicknessMeters = 32.0F,
        .dipEastTangent = 0.032F,
        .dipSouthTangent = 0.018F,
        .lateralVariationAmplitude = 0.18F,
        .caprockThresholdElevationMeters = 205.0F,
        .lateralBandWaveNumber = 0.00062F,
        .basinFloorSofteningWeight = 0.0F,
    };
    recipe.aeolianTransport = {
        .weight = 1.0F,
        .iterationCount = 6U,
        .windDirectionEast = -0.940F,
        .windDirectionSouth = -0.341F,
        .sandSupplyMeters = 128.0F,
        .saltationTransportRate = 0.22F,
        .duneWavelengthMeters = 1200.0F,
        .slipFaceSlopeTangent = 0.66F,
    };
    recipe.thermalTalus = {
        .weight = 0.45F,
        .iterationCount = 2U,
        .reposeSlopeTangent = 0.66F,
        .diffusionRate = 0.005F,
        .competentRockSlopeThreshold = 3.20F,
        .screeDepositionGain = 0.25F,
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
    case 10U:
        return buildFaultGorgeAndLandslideRecipe();
    case 11U:
        return buildRollingFoothillsRecipe();
    default:
        return buildDendriticCrestEvolutionRecipe();
    }
}

} // namespace derivean::terrain::meso_evolution
