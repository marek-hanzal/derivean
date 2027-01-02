// Cohesive 100% data-driven 11-operator planetary-to-Meso recipe compiler (338 lines; single mapping table owner
// sharing derived subaerial, hydrological, climatic, and tectonic drivers across all 11 MesoEvolutionRecipe parameter
// structs with bounded live GPU iteration budgets and zero-work skip when inactive).
#include "meso-evolution/fn/CompilePlanetaryMesoTileRecipe.hpp"

#include "meso-evolution/constant/PlanetaryMesoTileConstants.hpp"
#include "meso-evolution/schema/MesoEvolutionUniforms.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::terrain::meso_evolution {
namespace {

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
    // procedural strata, fracture, karst, and exfoliation phases across their 2,048 m overlap halo!
    recipe.seedSalt = mixPlanetarySeedSalt(tileKey.planetSeed);
    recipe.worldOriginEastMeters = summary.tileCenterEastMeters;
    recipe.worldOriginSouthMeters = summary.tileCenterSouthMeters;
    recipe.preserveSignedPlanetarySeed = true;

    const float biasedSeaLevelMeters =
        summary.hasPlanetaryStandingWater
            ? std::max(summary.seaLevelReferenceMeters + planetaryMesoElevationBiasMeters, 64.0F)
            : 0.0F;
    recipe.standingWaterDatumMeters = biasedSeaLevelMeters;
    recipe.channelWaterGradeSlope = 0.0F;

    const float subaerialActivity = smoothstepFloat(0.02F, 0.20F, summary.subaerialAreaFraction);
    const float reliefActivity = smoothstepFloat(18.0F, 260.0F, summary.elevationReliefMeters);
    const float highReliefActivity = smoothstepFloat(140.0F, 720.0F, summary.elevationReliefMeters);
    const float steepnessActivity = smoothstepFloat(0.05F, 0.36F, summary.meanSlopeGradient);

    // Operator 1: Strict macro-silhouette preservation over the planetary external seed (zero artificial DC uplift or
    // tilt so distant mountain silhouettes never rise or drop when entering the 20 km x 20 km Meso window).
    const float strikeAzimuthRadians = std::atan2(summary.regionalStrikeAxisSouth, summary.regionalStrikeAxisEast);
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
    const float dipMagnitude =
        lerpFloat(0.015F, 0.115F,
                  std::clamp(summary.meanOrogenicBeltEnvelope * 0.75F + summary.meanMacroStructuralIntensity * 0.35F,
                             0.0F, 1.0F));
    const float dipPerpendicularEast = -summary.regionalStrikeAxisSouth;
    const float dipPerpendicularSouth = summary.regionalStrikeAxisEast;
    recipe.bedrockStratigraphyHardness = {
        .weight = 1.0F,
        .baseHardness = baseHardness,
        .strataContrast =
            std::clamp(0.18F + 0.30F * sedimentaryCover + 0.16F * summary.meanCarbonateFraction, 0.14F, 0.56F),
        .strataThicknessMeters = lerpFloat(68.0F, 28.0F, sedimentaryCover),
        .dipEastTangent = dipPerpendicularEast * dipMagnitude,
        .dipSouthTangent = dipPerpendicularSouth * dipMagnitude,
        .lateralVariationAmplitude = std::clamp(0.18F + 0.24F * summary.meanLithosphereFabricStrength, 0.14F, 0.46F),
        .caprockThresholdElevationMeters =
            summary.meanElevationMeters + 0.35F * summary.elevationReliefMeters + planetaryMesoElevationBiasMeters,
        .lateralBandWaveNumber = 0.00058F,
        .basinFloorSofteningWeight = smoothstepFloat(0.35F, 0.85F, summary.meanWatershedConvergence) * 0.38F,
    };

    // Pure submerged abyssal tile fast path: skip all subaerial sculpting operators (zero extra GPU work!).
    if (subaerialActivity <= 1.0e-3F) {
        recipe.tectonicUpliftAndFault.weight = 0.0F;
        recipe.hydraulicErosionAndAlluvial.weight = 0.0F;
        recipe.hydraulicErosionAndAlluvial.coarseIterationCount = 0U;
        recipe.hydraulicErosionAndAlluvial.fineIterationCount = 0U;
        return recipe;
    }

    // Operator 3: Multi-scale hydraulic incision & alluvial deposition (humid + runoff + relief, bounded live budget).
    // Strictly requires hydrological moisture (standing water, runoff, or precipitation) and non-zero topographic
    // relief so airless or dead-flat surfaces never generate phantom river erosion.
    const float humidityFactor = 1.0F - smoothstepFloat(1.6F, 4.6F, summary.meanBudykoAridityIndex);
    const float runoffFactor = smoothstepFloat(0.05F, 18.0F, summary.meanRunoffDischargeCubicMetersPerSecond) +
                               smoothstepFloat(1.0e-8F, 6.0e-8F, summary.meanPrecipitationRateMetersPerSecond) * 0.65F;
    const float hydrologicalAvailability = std::clamp(
        std::min(runoffFactor, 1.0F) * 0.80F + (summary.hasPlanetaryStandingWater ? (0.48F * humidityFactor) : 0.0F),
        0.0F, 1.0F);
    const float hydraulicDrive = subaerialActivity * reliefActivity * hydrologicalAvailability;
    if (hydraulicDrive >= 0.12F) {
        // Keep coarse iteration count <= 34 so the 512x512 (~23.5 m/cell) hydraulic causal reach (<= 800 m) stays
        // strictly inside the 1,024 m cross-tile overlap halo (guaranteeing < 0.05 m cross-tile seam continuity!).
        const auto coarseIterations = static_cast<std::uint32_t>(std::lround(lerpFloat(24.0F, 32.0F, hydraulicDrive)));
        const auto fineIterations = static_cast<std::uint32_t>(std::lround(lerpFloat(6.0F, 9.0F, hydraulicDrive)));
        recipe.hydraulicErosionAndAlluvial = {
            .weight = std::clamp(hydraulicDrive * 0.96F, 0.0F, 0.96F),
            .coarseIterationCount = coarseIterations,
            .fineIterationCount = fineIterations,
            .rainfallRate =
                lerpFloat(0.125F, 0.185F, std::clamp(humidityFactor * 0.75F + runoffFactor * 0.25F, 0.0F, 1.0F)),
            .incisionCoefficient = lerpFloat(1.35F, 2.00F, reliefActivity),
            .transportCapacityCoefficient = lerpFloat(2.45F, 3.25F, hydraulicDrive),
            .alluvialDepositionRate = lerpFloat(0.24F, 0.38F, summary.meanWatershedConvergence),
            .valleyFlatteningFactor =
                lerpFloat(0.06F, 0.26F, summary.meanWatershedConvergence * (1.0F - steepnessActivity)),
            .channelBaseLevelMeters = biasedSeaLevelMeters,
            .maximumStepErosionMeters = lerpFloat(1.10F, 1.70F, hydraulicDrive),
            .erosionSlopeGateLow = 0.065F,
            .erosionSlopeGateHigh = 0.23F,
            .fineHeightScale = 0.22F,
            .preserveExistingRegimeMode = mesoHydraulicModeGeneralRecipe,
        };
    }

    // Operator 4: Thermal talus scree relaxation on steep subaerial slopes.
    const float talusDrive =
        subaerialActivity * std::clamp(steepnessActivity * 0.85F + reliefActivity * 0.30F, 0.0F, 1.0F);
    if (talusDrive >= 0.18F) {
        recipe.thermalTalus = {
            .weight = std::clamp(talusDrive * 0.72F, 0.0F, 0.72F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(3.0F, 5.0F, talusDrive))),
            .reposeSlopeTangent = lerpFloat(0.64F, 0.78F, crystallineShare),
            .diffusionRate = lerpFloat(0.008F, 0.015F, 1.0F - baseHardness * 0.5F),
            .competentRockSlopeThreshold = lerpFloat(1.75F, 3.10F, baseHardness),
            .screeDepositionGain = 0.34F,
        };
    }

    // Operator 5: Cold high-relief glacial trough widening & cirque steepening.
    const float coldFactor = 1.0F - smoothstepFloat(262.0F, 278.0F, summary.minimumSurfaceTemperatureKelvin);
    const float snowIceFactor = smoothstepFloat(25.0F, 420.0F, summary.meanSnowMassKilogramsPerSquareMeter) +
                                smoothstepFloat(1.5F, 35.0F, summary.meanGlacialErosionDepthMeters);
    const float glacialDrive = subaerialActivity * highReliefActivity *
                               std::clamp(coldFactor * 0.70F + std::min(snowIceFactor, 1.0F) * 0.55F, 0.0F, 1.0F);
    if (glacialDrive >= 0.24F) {
        const float signedEquilibriumMeters =
            lerpFloat(summary.meanElevationMeters - 0.15F * summary.elevationReliefMeters,
                      summary.minimumElevationMeters + 0.35F * summary.elevationReliefMeters, coldFactor);
        recipe.glacialTrough = {
            .weight = std::clamp(glacialDrive * 0.76F, 0.0F, 0.76F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(4.0F, 8.0F, glacialDrive))),
            .equilibriumElevationMeters = signedEquilibriumMeters + planetaryMesoElevationBiasMeters,
            .scourStrength = lerpFloat(0.30F, 0.62F, glacialDrive),
            .troughWideningFactor = lerpFloat(0.32F, 0.68F, glacialDrive),
            .cirqueHeadwallSteepening = lerpFloat(0.28F, 0.62F, glacialDrive),
        };
    }

    // Operator 6: Aeolian saltation & dune transport driven by #687 prevailing wind & aridity.
    const float windSpeedMetersPerSecond = summary.meanPrevailingWindSpeedMetersPerSecond;
    const float aridityFactor = smoothstepFloat(1.8F, 4.4F, summary.meanBudykoAridityIndex);
    const float windTransportFactor = smoothstepFloat(3.5F, 11.0F, windSpeedMetersPerSecond);
    const float sandSupplyFactor =
        smoothstepFloat(0.3F, 10.0F,
                        summary.meanSiliciclasticThicknessMeters + summary.meanSoilThicknessMeters * 0.5F) *
        (1.0F - 0.65F * summary.meanSedimentLithificationFraction);
    const float aeolianDrive = subaerialActivity * aridityFactor * windTransportFactor *
                               std::clamp(0.35F + 0.65F * sandSupplyFactor, 0.0F, 1.0F) *
                               (1.0F - 0.65F * steepnessActivity);
    if (aeolianDrive >= 0.22F) {
        const float windLength =
            std::hypot(summary.prevailingWindEastMetersPerSecond, summary.prevailingWindSouthMetersPerSecond);
        const float windDirectionEast =
            (windLength > 1.0e-4F) ? (summary.prevailingWindEastMetersPerSecond / windLength) : 0.8660254F;
        const float windDirectionSouth =
            (windLength > 1.0e-4F) ? (summary.prevailingWindSouthMetersPerSecond / windLength) : 0.50F;
        recipe.aeolianTransport = {
            .weight = std::clamp(aeolianDrive * 0.82F, 0.0F, 0.82F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(4.0F, 10.0F, aeolianDrive))),
            .windDirectionEast = windDirectionEast,
            .windDirectionSouth = windDirectionSouth,
            .sandSupplyMeters = lerpFloat(4.0F, 14.0F, aeolianDrive),
            .saltationTransportRate = lerpFloat(0.32F, 0.72F, windTransportFactor),
            .duneWavelengthMeters = lerpFloat(360.0F, 640.0F, windTransportFactor),
            .slipFaceSlopeTangent = 0.62F,
        };
    }

    // Operator 7: Shoreline wave abrasion & longshore drift strictly when the tile crosses standing water datum.
    const float coastalCrossingActivity = summary.hasPlanetaryStandingWater
                                              ? smoothstepFloat(0.015F, 0.14F, summary.shorelineCrossingFraction) *
                                                    smoothstepFloat(0.02F, 0.18F, summary.submergedAreaFraction) *
                                                    subaerialActivity
                                              : 0.0F;
    if (coastalCrossingActivity >= 0.18F) {
        const float windLength =
            std::hypot(summary.prevailingWindEastMetersPerSecond, summary.prevailingWindSouthMetersPerSecond);
        const float waveDirectionEast =
            (windLength > 1.0e-4F) ? (summary.prevailingWindEastMetersPerSecond / windLength) : -0.35F;
        const float waveDirectionSouth =
            (windLength > 1.0e-4F) ? (summary.prevailingWindSouthMetersPerSecond / windLength) : -0.9367F;
        const float waveEnergy =
            std::clamp(0.45F + 0.55F * smoothstepFloat(0.4F, 3.2F, summary.meanWaveHeightMeters), 0.35F, 1.0F);
        recipe.coastalAbrasionAndDrift = {
            .weight = std::clamp(coastalCrossingActivity * 0.85F, 0.0F, 0.85F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(4.0F, 8.0F, coastalCrossingActivity))),
            .waterSurfaceElevationMeters = biasedSeaLevelMeters,
            .waveEnergy = waveEnergy,
            .waveDirectionEast = waveDirectionEast,
            .waveDirectionSouth = waveDirectionSouth,
            .headlandAbrasionRate = lerpFloat(0.40F, 0.72F, waveEnergy),
            .waveCutPlatformDepthMeters = 2.5F,
            .longshoreDriftRate = lerpFloat(0.44F, 0.76F, waveEnergy),
            .embaymentBeachWidthMeters = 260.0F,
        };
    }

    // Operator 8: Effusive flow & downwind tephra under high magmatic thermal flux or thick extrusive edifice.
    const float magmaticDrive =
        subaerialActivity *
        std::clamp(smoothstepFloat(0.45F, 6.0F, summary.maximumThermalFluxWattsPerSquareMeter) * 0.85F +
                       smoothstepFloat(35.0F, 260.0F, summary.meanExtrusiveEdificeThicknessMeters) * 0.55F,
                   0.0F, 1.0F);
    if (magmaticDrive >= 0.32F) {
        const float windLength =
            std::hypot(summary.prevailingWindEastMetersPerSecond, summary.prevailingWindSouthMetersPerSecond);
        const float tephraWindEast =
            (windLength > 1.0e-4F) ? (summary.prevailingWindEastMetersPerSecond / windLength) : 0.8660254F;
        const float tephraWindSouth =
            (windLength > 1.0e-4F) ? (summary.prevailingWindSouthMetersPerSecond / windLength) : 0.50F;
        recipe.effusiveFlowAndTephra = {
            .weight = std::clamp(magmaticDrive * 0.75F, 0.0F, 0.75F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(6.0F, 12.0F, magmaticDrive))),
            // Planetary mode resolves world-locked 8 km fissure centers directly in world space (tile-independent).
            .primarySourceEastMeters = 0.0F,
            .primarySourceSouthMeters = 0.0F,
            .fissureLengthMeters = lerpFloat(850.0F, 1450.0F, magmaticDrive),
            .fissureAzimuthRadians = strikeAzimuthRadians,
            .effusionVolumeRate = lerpFloat(1.4F, 2.8F, magmaticDrive),
            .yieldStrengthMeters = 2.4F,
            .coolingSolidificationRate = 0.014F,
            .tephraFalloutDepthMeters = lerpFloat(3.0F, 10.0F, magmaticDrive),
            .tephraWindDirectionEast = tephraWindEast,
            .tephraWindDirectionSouth = tephraWindSouth,
            .tephraDispersionLengthMeters = 2000.0F,
        };
    }

    // Operator 9: Soluble carbonate dissolution strictly on dominant humid carbonate bedrock (>= 42% carbonate).
    // Place poljeBaseElevationMeters below tile minimum so dissolution carves dolines without artificially lifting
    // lowland valley floors above their planetary seed elevation!
    const float solubleDrive = subaerialActivity * smoothstepFloat(0.42F, 0.72F, summary.meanCarbonateFraction) *
                               smoothstepFloat(0.22F, 0.78F, humidityFactor) *
                               smoothstepFloat(274.0F, 286.0F, summary.meanSurfaceTemperatureKelvin);
    if (solubleDrive >= 0.25F) {
        recipe.karstDissolution = {
            .weight = std::clamp(solubleDrive * 0.76F, 0.0F, 0.76F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(4.0F, 8.0F, solubleDrive))),
            .solubleHardnessThreshold = 0.48F,
            .fractureSpacingMeters = lerpFloat(820.0F, 520.0F, solubleDrive),
            .fractureAzimuthRadians = strikeAzimuthRadians + 0.52F,
            .dissolutionRate = lerpFloat(0.45F, 0.85F, solubleDrive),
            .dolineCollapseDepthMeters = lerpFloat(8.0F, 22.0F, solubleDrive),
            .towerReliefPreservation = 0.88F,
            .poljeBaseElevationMeters =
                std::max(summary.minimumElevationMeters + planetaryMesoElevationBiasMeters - 20.0F, 32.0F),
        };
    }

    // Operator 10: Gravity-driven slope mass wasting on steep, damaged, or wet high-relief terrain.
    const float failureSusceptibility =
        subaerialActivity * smoothstepFloat(0.14F, 0.42F, summary.steepSlopeAreaFraction) * highReliefActivity *
        std::clamp(0.40F + 0.45F * summary.meanBrittleDamage + 0.30F * humidityFactor, 0.0F, 1.0F);
    if (failureSusceptibility >= 0.40F) {
        recipe.massWastingLandslide = {
            .weight = std::clamp(failureSusceptibility * 0.74F, 0.0F, 0.74F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(6.0F, 12.0F, failureSusceptibility))),
            .failureSlopeThresholdTangent = lerpFloat(0.54F, 0.40F, summary.meanBrittleDamage),
            .headscarpDropMeters = lerpFloat(14.0F, 34.0F, failureSusceptibility),
            .runoutMobilityFactor = lerpFloat(0.52F, 0.72F, humidityFactor),
            .debrisHummockAmplitudeMeters = lerpFloat(3.5F, 8.0F, failureSusceptibility),
            .triggerSeedOffset = recipe.seedSalt ^ 0x41B9U,
        };
    }

    // Operator 11: Freeze-thaw cryoplanation scarps & exfoliation sheeting on cold or competent crystalline uplands.
    const float cryogenicDrive = subaerialActivity * reliefActivity *
                                 smoothstepFloat(250.0F, 274.0F, summary.meanSurfaceTemperatureKelvin) *
                                 (1.0F - smoothstepFloat(273.0F, 285.0F, summary.minimumSurfaceTemperatureKelvin));
    const float exfoliationDrive =
        subaerialActivity * highReliefActivity * smoothstepFloat(0.56F, 0.82F, baseHardness) *
        smoothstepFloat(0.25F, 0.70F, summary.meanFelsicFraction + summary.meanMaficFraction * 0.5F);
    const float weatheringDrive = std::max(cryogenicDrive, exfoliationDrive);
    if (weatheringDrive >= 0.24F) {
        const float signedFreezeElevationMeters =
            summary.meanElevationMeters +
            std::clamp((summary.meanSurfaceTemperatureKelvin - 273.15F) / 0.0065F, -600.0F, 1200.0F);
        recipe.freezeThawAndExfoliation = {
            .weight = std::clamp(weatheringDrive * 0.72F, 0.0F, 0.72F),
            .iterationCount = static_cast<std::uint32_t>(std::lround(lerpFloat(2.0F, 5.0F, weatheringDrive))),
            .freezeElevationMeters = signedFreezeElevationMeters + planetaryMesoElevationBiasMeters,
            .cryogenicScarpStrength = std::clamp(cryogenicDrive * 0.82F, 0.0F, 0.82F),
            .solifluctionLobeStrength = std::clamp(cryogenicDrive * 0.45F, 0.0F, 0.45F),
            .exfoliationSheetingStrength = std::clamp(exfoliationDrive * 0.85F, 0.0F, 0.85F),
            .exfoliationShellSpacingMeters = 96.0F,
            .exfoliationHardnessThreshold = 0.66F,
        };
    }

    return recipe;
}

} // namespace derivean::terrain::meso_evolution
