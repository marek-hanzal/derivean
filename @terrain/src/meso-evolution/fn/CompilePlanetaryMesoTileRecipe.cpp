// Cohesive 100% data-driven 11-operator planetary-to-Meso recipe compiler (370 lines): maps continuous 12-channel
// per-cell operator-space maxima (zero hard tile-mean binary cutoffs, > 0.02 zero-work skip guard) and all physical
// tile summary observables (including impact basin, tectonic strain/convergence, crustal thickness, and peak slope)
// into bounded live GPU iteration budgets that stay strictly inside the 1,024 m cross-tile overlap halo.
#include "meso-evolution/fn/CompilePlanetaryMesoTileRecipe.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/fn/EvaluatePlanetaryOperatorWeights.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::terrain::meso_evolution {
namespace {

constexpr float operatorDispatchWeightThreshold = 0.02F;

[[nodiscard]] float smoothstepFloat(float edgeLow, float edgeHigh, float value) noexcept {
    if (edgeHigh <= edgeLow) {
        return value >= edgeHigh ? 1.0F : 0.0F;
    }
    const float normalized = std::clamp((value - edgeLow) / (edgeHigh - edgeLow), 0.0F, 1.0F);
    return normalized * normalized * (3.0F - 2.0F * normalized);
}

[[nodiscard]] std::uint32_t mixPlanetarySeedSalt(std::uint64_t planetSeed) noexcept {
    std::uint64_t mixed = planetSeed ^ 0x9E3779B97F4A7C15ULL;
    mixed = (mixed ^ (mixed >> 30U)) * 0xBF58476D1CE4E5B9ULL;
    mixed = (mixed ^ (mixed >> 27U)) * 0x94D049BB133111EBULL;
    mixed ^= (mixed >> 31U);
    return static_cast<std::uint32_t>(mixed & 0xFFFFFFFFULL) | 1U;
}

[[nodiscard]] float lerpFloat(float startValue, float endValue, float factor) noexcept {
    return startValue + (endValue - startValue) * factor;
}

} // namespace

MesoEvolutionRecipe compilePlanetaryMesoTileRecipe(const PlanetaryTilePhysicalSummary& summary,
                                                   const PlanetaryMesoTileKey& tileKey) noexcept {
    MesoEvolutionRecipe recipe{};
    recipe.domainSpanMeters = liveMesoTileTotalSpanMeters;
    // World-locked seed salt derives ONLY from planetSeed (never tile coordinates!) so adjacent tiles share exact
    // procedural strata, fracture, karst, and exfoliation phases across their 2,048 m overlap halo.
    recipe.seedSalt = mixPlanetarySeedSalt(tileKey.planetSeed);
    recipe.worldOriginEastMeters = summary.tileCenterEastMeters;
    recipe.worldOriginSouthMeters = summary.tileCenterSouthMeters;
    recipe.preserveSignedPlanetarySeed = true;
    recipe.usePerCellOperatorWeightMaps = summary.hasPerCellOperatorWeightMaps;

    const float biasedSeaLevelMeters =
        summary.hasPlanetaryStandingWater
            ? std::max(summary.seaLevelReferenceMeters + planetaryMesoElevationBiasMeters, 64.0F)
            : 0.0F;
    recipe.standingWaterDatumMeters = biasedSeaLevelMeters;
    recipe.channelWaterGradeSlope = 0.0F;

    const PlanetaryOperatorWeightsSample activeMaxima = summary.hasPerCellOperatorWeightMaps
                                                            ? summary.maximumOperatorWeights
                                                            : evaluatePlanetaryOperatorWeightsFromSummary(summary);
    const float subaerialActivity = smoothstepFloat(0.02F, 0.20F, summary.subaerialAreaFraction);
    const float reliefActivity = smoothstepFloat(18.0F, 260.0F, summary.elevationReliefMeters);
    const float steepnessActivity = smoothstepFloat(0.05F, 0.36F, summary.meanSlopeGradient);
    const float peakSlopeActivity =
        smoothstepFloat(0.14F, 0.65F, std::max(summary.maximumSlopeGradient, summary.meanSlopeGradient));
    const float strainActivity = smoothstepFloat(1.5e-16F, 2.5e-15F, std::abs(summary.meanTectonicStrainRatePerSecond));
    const float convergenceActivity =
        smoothstepFloat(0.5e-16F, 1.5e-15F, std::max(summary.meanSignedConvergencePerSecond, 0.0F));
    const float crustalThicknessActivity = smoothstepFloat(34000.0F, 48000.0F, summary.meanCrustalThicknessMeters);
    const float humidityFactor = 1.0F - smoothstepFloat(1.6F, 4.6F, summary.meanBudykoAridityIndex);
    const float strikeAzimuthRadians = std::atan2(summary.regionalStrikeAxisSouth, summary.regionalStrikeAxisEast);

    // Wire preserved multi-ring impact basin, dip-scarp asymmetry, submerged glacial trough reach, soluble tower &
    // moraine.
    recipe.impactBasinWeight = std::clamp(summary.maximumPreservedImpactBasinWeight, 0.0F, 1.0F);
    recipe.impactBasinRadiusMeters = std::max(summary.maximumPreservedImpactBasinRadiusMeters, 0.0F);

    // Operator 1: Strict macro-silhouette preservation over the planetary external seed (zero artificial DC uplift).
    recipe.tectonicUpliftAndFault = {
        .weight = 1.0F,
        .baseElevationMeters = summary.meanElevationMeters + planetaryMesoElevationBiasMeters,
        .regionalSlopeEast = 0.0F,
        .regionalSlopeSouth = 0.0F,
        .upliftAmplitudeMeters = 0.0F,
        .basinTroughDepthMeters = 0.0F,
        .faultThrowMeters = 0.0F,
        .faultAzimuthRadians = strikeAzimuthRadians,
        .faultCurveAmplitudeMeters = 0.0F,
        .blockTiltDifferential = 0.0F,
    };

    // Operator 2: World-locked dipping bedrock stratigraphy & lithological hardness field (always active, 1 fast pass).
    const float crystallineShare = std::clamp(summary.meanMaficFraction + summary.meanFelsicFraction, 0.0F, 1.0F);
    const float sedimentaryCover =
        smoothstepFloat(0.5F, 16.0F, summary.meanSiliciclasticThicknessMeters + summary.meanEvaporiteThicknessMeters);
    const float baseHardness =
        std::clamp(0.42F + 0.30F * crystallineShare + 0.18F * summary.meanSedimentLithificationFraction -
                       0.22F * summary.meanBrittleDamage -
                       0.16F * sedimentaryCover * (1.0F - summary.meanSedimentLithificationFraction),
                   0.18F, 0.88F);
    const float structuralTiltDrive =
        std::clamp(summary.meanOrogenicBeltEnvelope * 0.55F + summary.meanMacroStructuralIntensity * 0.30F +
                       strainActivity * 0.35F + convergenceActivity * 0.25F,
                   0.0F, 1.0F);
    const float dipMagnitude = lerpFloat(0.018F, 0.145F, structuralTiltDrive);
    const float dipPerpendicularEast = -summary.regionalStrikeAxisSouth;
    const float dipPerpendicularSouth = summary.regionalStrikeAxisEast;
    const float strataContrast =
        std::clamp(0.18F + 0.32F * sedimentaryCover + 0.18F * summary.meanCarbonateFraction, 0.14F, 0.62F);
    recipe.dipScarpAsymmetry = std::clamp(strataContrast * smoothstepFloat(0.03F, 0.11F, dipMagnitude) *
                                              summary.meanSedimentLithificationFraction,
                                          0.0F, 1.0F);
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = baseHardness,
        .strataContrast = strataContrast,
        .strataThicknessMeters = lerpFloat(68.0F, 26.0F, sedimentaryCover),
        .dipEastTangent = dipPerpendicularEast * dipMagnitude,
        .dipSouthTangent = dipPerpendicularSouth * dipMagnitude,
        .lateralVariationAmplitude = std::clamp(
            0.18F + 0.24F * summary.meanLithosphereFabricStrength + 0.12F * crustalThicknessActivity, 0.14F, 0.52F),
        .caprockThresholdElevationMeters =
            summary.meanElevationMeters + 0.35F * summary.elevationReliefMeters + planetaryMesoElevationBiasMeters,
        .lateralBandWaveNumber = 0.00058F,
        .basinFloorSofteningWeight = smoothstepFloat(0.30F, 0.85F, summary.meanWatershedConvergence) * 0.48F,
    };

    // Pure submerged abyssal tile fast path: zero subaerial or coastal/fjord activity -> zero GPU sculpting work.
    if (subaerialActivity <= 1.0e-3F && activeMaxima.coastalWeight <= operatorDispatchWeightThreshold &&
        activeMaxima.glacialWeight <= operatorDispatchWeightThreshold) {
        recipe.tectonicUpliftAndFault.weight = 0.0F;
        recipe.hydraulicErosionAndAlluvial.weight = 0.0F;
        recipe.hydraulicErosionAndAlluvial.coarseIterationCount = 0U;
        recipe.hydraulicErosionAndAlluvial.fineIterationCount = 0U;
        return recipe;
    }

    const bool perCellMode = recipe.usePerCellOperatorWeightMaps;
    const float basinLowSlopeFactor = std::clamp(summary.meanWatershedConvergence * (1.0F - steepnessActivity) +
                                                     0.55F * activeMaxima.piedmontFanAndTerraceWeight,
                                                 0.0F, 1.0F);
    recipe.piedmontFanGain = std::clamp(activeMaxima.piedmontFanAndTerraceWeight, 0.0F, 1.0F);
    recipe.fluvialTerraceGain = std::clamp(basinLowSlopeFactor, 0.0F, 1.0F);

    // Operator 3: Multi-scale hydraulic incision, arid flash-flood rills (#676), piedmont fans (#700) & terraces
    // (#699).
    if (activeMaxima.hydraulicWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.hydraulicWeight;
        // Keep coarse iterations <= 32 so 512x512 (~23.5 m/cell) causal reach stays strictly inside the 1,024 m halo.
        const std::uint32_t coarseIterations =
            perCellMode ? 28U : static_cast<std::uint32_t>(std::lround(lerpFloat(24.0F, 32.0F, drive)));
        const std::uint32_t fineIterations =
            perCellMode ? 7U : static_cast<std::uint32_t>(std::lround(lerpFloat(6.0F, 9.0F, drive)));
        recipe.hydraulicErosionAndAlluvial = {
            .weight = std::clamp(drive * 0.96F, 0.0F, 0.96F),
            .coarseIterationCount = coarseIterations,
            .fineIterationCount = fineIterations,
            .rainfallRate = perCellMode ? 0.165F : lerpFloat(0.135F, 0.190F, humidityFactor),
            .incisionCoefficient = perCellMode ? 1.85F : lerpFloat(1.40F, 2.15F, reliefActivity),
            .transportCapacityCoefficient = perCellMode ? 3.05F : lerpFloat(2.55F, 3.35F, drive),
            .alluvialDepositionRate = perCellMode ? 0.38F : lerpFloat(0.28F, 0.46F, basinLowSlopeFactor),
            // Allow valley flattening up to 0.72 in broad low-slope alluvial basins (modulated per cell by
            // OpWeightsC.z).
            .valleyFlatteningFactor = perCellMode ? 0.72F : lerpFloat(0.10F, 0.72F, basinLowSlopeFactor),
            .channelBaseLevelMeters = biasedSeaLevelMeters,
            .maximumStepErosionMeters = perCellMode ? 1.60F : lerpFloat(1.15F, 1.85F, drive),
            .erosionSlopeGateLow = 0.055F,
            .erosionSlopeGateHigh = 0.22F,
            .fineHeightScale = 0.22F,
            .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
        };
    }

    // Operator 4: Thermal talus scree relaxation & diffusive upland/foothill rounding.
    if (activeMaxima.talusWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.talusWeight;
        const float diffusiveFoothillBlend =
            (1.0F - steepnessActivity) *
            smoothstepFloat(0.25F, 0.75F, 1.0F - baseHardness + summary.meanSoilThicknessMeters);
        recipe.thermalTalus = {
            .weight = std::clamp(drive * 0.78F, 0.0F, 0.78F),
            .iterationCount = perCellMode ? 4U : static_cast<std::uint32_t>(std::lround(lerpFloat(3.0F, 6.0F, drive))),
            .reposeSlopeTangent =
                lerpFloat(lerpFloat(0.64F, 0.78F, crystallineShare), 0.44F, diffusiveFoothillBlend * 0.65F),
            .diffusionRate = lerpFloat(
                0.010F, 0.026F, std::clamp(diffusiveFoothillBlend * 0.65F + (1.0F - baseHardness) * 0.35F, 0.0F, 1.0F)),
            .competentRockSlopeThreshold = lerpFloat(1.45F, 3.10F, baseHardness),
            .screeDepositionGain = 0.36F,
        };
    }

    // Operator 5: Glacial U-trough widening, cirque steepening & cold-coast submerged glacial troughs (#675).
    if (activeMaxima.glacialWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.glacialWeight;
        const float coldFactor = 1.0F - smoothstepFloat(262.0F, 278.0F, summary.minimumSurfaceTemperatureKelvin);
        const float coastalTroughFactor =
            summary.hasPlanetaryStandingWater
                ? std::clamp(std::max(activeMaxima.coastalWeight,
                                      smoothstepFloat(0.01F, 0.12F, summary.shorelineCrossingFraction)),
                             0.0F, 1.0F)
                : 0.0F;
        recipe.submergedGlacialTroughDepthMeters = coastalTroughFactor * coldFactor * 140.0F;
        const float baseEquilibriumSignedMeters =
            lerpFloat(summary.meanElevationMeters - 0.18F * summary.elevationReliefMeters,
                      summary.minimumElevationMeters + 0.25F * summary.elevationReliefMeters, coldFactor);
        const float coastalAdjustedEquilibriumSignedMeters = lerpFloat(
            baseEquilibriumSignedMeters, summary.seaLevelReferenceMeters - recipe.submergedGlacialTroughDepthMeters,
            coastalTroughFactor * 0.85F);
        recipe.glacialTrough = {
            .weight = std::clamp(drive * 0.82F, 0.0F, 0.82F),
            .iterationCount = perCellMode ? 6U : static_cast<std::uint32_t>(std::lround(lerpFloat(4.0F, 8.0F, drive))),
            .equilibriumElevationMeters = coastalAdjustedEquilibriumSignedMeters + planetaryMesoElevationBiasMeters,
            .scourStrength = perCellMode ? 0.56F : lerpFloat(0.32F, 0.66F, drive),
            .troughWideningFactor = perCellMode ? 0.62F : lerpFloat(0.36F, 0.72F, drive),
            .cirqueHeadwallSteepening = perCellMode ? 0.54F : lerpFloat(0.30F, 0.64F, drive),
        };
    }

    // Operator 6: Aeolian saltation & deep-erg megadunes (continuous 45..80 m sand supply in hyper-arid ergs).
    if (activeMaxima.aeolianWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.aeolianWeight;
        const float windLength =
            std::hypot(summary.prevailingWindEastMetersPerSecond, summary.prevailingWindSouthMetersPerSecond);
        const float windDirectionEast =
            (windLength > 1.0e-4F) ? (summary.prevailingWindEastMetersPerSecond / windLength) : 0.8660254F;
        const float windDirectionSouth =
            (windLength > 1.0e-4F) ? (summary.prevailingWindSouthMetersPerSecond / windLength) : 0.50F;
        const float windTransportFactor = smoothstepFloat(3.0F, 11.0F, summary.meanPrevailingWindSpeedMetersPerSecond);
        const float hyperAridErgFactor =
            smoothstepFloat(2.2F, 4.4F, summary.meanBudykoAridityIndex) * (1.0F - 0.55F * steepnessActivity);
        recipe.megaduneReliefScale = std::clamp(hyperAridErgFactor * drive, 0.0F, 1.0F);
        recipe.aeolianTransport = {
            .weight = std::clamp(drive * 0.90F, 0.0F, 0.90F),
            .iterationCount =
                perCellMode ? 10U : static_cast<std::uint32_t>(std::lround(lerpFloat(6.0F, 14.0F, drive))),
            .windDirectionEast = windDirectionEast,
            .windDirectionSouth = windDirectionSouth,
            .sandSupplyMeters =
                perCellMode ? 64.0F : lerpFloat(14.0F, 78.0F, std::max(drive * 0.65F, hyperAridErgFactor)),
            .saltationTransportRate = lerpFloat(0.34F, 0.74F, std::max(windTransportFactor, 0.45F)),
            .duneWavelengthMeters = lerpFloat(420.0F, 920.0F, std::max(windTransportFactor, hyperAridErgFactor)),
            .slipFaceSlopeTangent = 0.64F,
        };
    }

    // Operator 7: Unified coastal beach <-> cliff abrasion, wave-cut platforms, spits & headland spires (12..16 steps).
    if (activeMaxima.coastalWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.coastalWeight;
        const float windLength =
            std::hypot(summary.prevailingWindEastMetersPerSecond, summary.prevailingWindSouthMetersPerSecond);
        const float waveDirectionEast =
            (windLength > 1.0e-4F) ? (summary.prevailingWindEastMetersPerSecond / windLength) : -0.35F;
        const float waveDirectionSouth =
            (windLength > 1.0e-4F) ? (summary.prevailingWindSouthMetersPerSecond / windLength) : -0.9367F;
        const float waveEnergy =
            std::clamp(0.45F + 0.55F * smoothstepFloat(0.35F, 3.2F, summary.meanWaveHeightMeters), 0.35F, 1.0F);
        recipe.coastalCliffRatioHint = std::clamp(peakSlopeActivity * 0.60F + baseHardness * 0.40F, 0.05F, 0.98F);
        recipe.coastalAbrasionAndDrift = {
            .weight = std::clamp(drive * 0.92F, 0.0F, 0.92F),
            .iterationCount =
                perCellMode ? 14U : static_cast<std::uint32_t>(std::lround(lerpFloat(12.0F, 16.0F, drive))),
            .waterSurfaceElevationMeters = biasedSeaLevelMeters,
            .waveEnergy = waveEnergy,
            .waveDirectionEast = waveDirectionEast,
            .waveDirectionSouth = waveDirectionSouth,
            .headlandAbrasionRate = lerpFloat(0.48F, 0.84F, waveEnergy),
            .waveCutPlatformDepthMeters = 2.8F,
            .longshoreDriftRate = lerpFloat(0.50F, 0.86F, waveEnergy),
            .embaymentBeachWidthMeters = 320.0F,
        };
    }

    // Operator 8: Effusive fissure flow, stepped basaltic trap benches & downwind tephra (#677).
    if (activeMaxima.effusiveWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.effusiveWeight;
        const float windLength =
            std::hypot(summary.prevailingWindEastMetersPerSecond, summary.prevailingWindSouthMetersPerSecond);
        const float tephraWindEast =
            (windLength > 1.0e-4F) ? (summary.prevailingWindEastMetersPerSecond / windLength) : 0.8660254F;
        const float tephraWindSouth =
            (windLength > 1.0e-4F) ? (summary.prevailingWindSouthMetersPerSecond / windLength) : 0.50F;
        recipe.effusiveFlowAndTephra = {
            .weight = std::clamp(drive * 0.86F, 0.0F, 0.86F),
            .iterationCount =
                perCellMode ? 16U : static_cast<std::uint32_t>(std::lround(lerpFloat(12.0F, 22.0F, drive))),
            .primarySourceEastMeters = 0.0F,
            .primarySourceSouthMeters = 0.0F,
            .fissureLengthMeters = lerpFloat(950.0F, 1650.0F, drive),
            .fissureAzimuthRadians = strikeAzimuthRadians,
            .effusionVolumeRate = perCellMode ? 3.2F : lerpFloat(1.8F, 3.8F, drive),
            .yieldStrengthMeters = 2.1F,
            .coolingSolidificationRate = 0.011F,
            .tephraFalloutDepthMeters = perCellMode ? 12.0F : lerpFloat(4.0F, 16.0F, drive),
            .tephraWindDirectionEast = tephraWindEast,
            .tephraWindDirectionSouth = tephraWindSouth,
            .tephraDispersionLengthMeters = 2200.0F,
        };
    }

    // Operator 9: Soluble carbonate dissolution, clustered towers & plateau dolines (zero 42% tile-mean cutoff!).
    if (activeMaxima.solubleDissolutionWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.solubleDissolutionWeight;
        const float warmLowSlopeTowerFactor = smoothstepFloat(278.0F, 294.0F, summary.meanSurfaceTemperatureKelvin) *
                                              humidityFactor * (1.0F - 0.55F * steepnessActivity);
        recipe.solubleTowerFactor = std::clamp(drive * (0.35F + 0.65F * warmLowSlopeTowerFactor), 0.0F, 1.0F);
        recipe.karstDissolution = {
            .weight = std::clamp(drive * 0.88F, 0.0F, 0.88F),
            .iterationCount = perCellMode ? 8U : static_cast<std::uint32_t>(std::lround(lerpFloat(6.0F, 10.0F, drive))),
            .solubleHardnessThreshold = 0.44F,
            .fractureSpacingMeters = lerpFloat(820.0F, 520.0F, drive),
            .fractureAzimuthRadians = strikeAzimuthRadians + 0.52F,
            .dissolutionRate = perCellMode ? 0.82F : lerpFloat(0.50F, 0.96F, drive),
            .dolineCollapseDepthMeters = perCellMode ? 28.0F : lerpFloat(12.0F, 34.0F, drive),
            .towerReliefPreservation = 0.92F,
            .poljeBaseElevationMeters =
                std::max(summary.minimumElevationMeters + planetaryMesoElevationBiasMeters - 16.0F, 32.0F),
        };
    }

    // Operator 10: Slope mass wasting & tectonic fault-gorge runout (bounded strictly within 1,024 m overlap halo).
    if (activeMaxima.massWastingWeight > operatorDispatchWeightThreshold) {
        const float drive = activeMaxima.massWastingWeight;
        recipe.faultGorgeScale = std::clamp((strainActivity * 0.50F + summary.meanBrittleDamage * 0.50F) *
                                                std::max(summary.meanOrogenicBeltEnvelope, peakSlopeActivity),
                                            0.0F, 1.0F);
        recipe.massWastingLandslide = {
            .weight = std::clamp(drive * 0.84F, 0.0F, 0.84F),
            .iterationCount =
                perCellMode ? 16U : static_cast<std::uint32_t>(std::lround(lerpFloat(12.0F, 22.0F, drive))),
            .failureSlopeThresholdTangent =
                lerpFloat(0.52F, 0.36F, std::max(summary.meanBrittleDamage, strainActivity)),
            .headscarpDropMeters = perCellMode ? 44.0F : lerpFloat(22.0F, 58.0F, drive),
            .runoutMobilityFactor = lerpFloat(0.56F, 0.78F, humidityFactor),
            .debrisHummockAmplitudeMeters = perCellMode ? 12.0F : lerpFloat(5.5F, 16.0F, drive),
            .triggerSeedOffset = recipe.seedSalt ^ 0x41B9U,
        };
    }

    // Operator 11: Batholith exfoliation domes, freeze-thaw cryoplanation scarps & thawed glacial moraine/kettle
    // (#702).
    const float weatheringDrive = std::max(activeMaxima.exfoliationWeight, activeMaxima.cryogenicOrMoraineWeight);
    if (weatheringDrive > operatorDispatchWeightThreshold) {
        const float signedFreezeElevationMeters =
            summary.meanElevationMeters +
            std::clamp((summary.meanSurfaceTemperatureKelvin - 273.15F) / 0.0065F, -600.0F, 1200.0F);
        const float moraineThawFactor = smoothstepFloat(1.2F, 18.0F, summary.meanGlacialErosionDepthMeters) *
                                        smoothstepFloat(271.0F, 276.0F, summary.meanSurfaceTemperatureKelvin) *
                                        (1.0F - smoothstepFloat(283.0F, 290.0F, summary.meanSurfaceTemperatureKelvin));
        recipe.moraineKettleFactor = std::clamp(activeMaxima.cryogenicOrMoraineWeight *
                                                    std::max(moraineThawFactor, 0.35F * (1.0F - steepnessActivity)),
                                                0.0F, 1.0F);
        recipe.freezeThawAndExfoliation = {
            .weight = std::clamp(weatheringDrive * 0.84F, 0.0F, 0.84F),
            .iterationCount =
                perCellMode ? 4U : static_cast<std::uint32_t>(std::lround(lerpFloat(3.0F, 6.0F, weatheringDrive))),
            .freezeElevationMeters = signedFreezeElevationMeters + planetaryMesoElevationBiasMeters,
            .cryogenicScarpStrength = std::clamp(activeMaxima.cryogenicOrMoraineWeight * 0.88F, 0.0F, 0.88F),
            .solifluctionLobeStrength = std::clamp(activeMaxima.cryogenicOrMoraineWeight * 0.50F, 0.0F, 0.50F),
            .exfoliationSheetingStrength = std::clamp(activeMaxima.exfoliationWeight * 0.92F, 0.0F, 0.92F),
            .exfoliationShellSpacingMeters = 96.0F,
            .exfoliationHardnessThreshold = 0.58F,
        };
    }

    return recipe;
}

} // namespace derivean::terrain::meso_evolution
