#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::terrainArchetypes::detail {

struct OrogenicGeomorphologyFactors {
    double talusApronWeight = 0.0;
    double cirqueBowlWeight = 0.0;
    double foliationPhase = 0.5;
    double couloirConcavity = 0.0;
    double buttressExposure = 0.0;
    double structuralBenchMask = 0.0;
};

struct OrogenicSurfaceMatterResult {
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = defaultSolidCrustRoughness;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    float snowIceCoverFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterIgneousGranite;
    float secondaryMatterBlend = 0.0f;
};

// Shared Band A/B/C alpine surface matter & optical attribution driven strictly by raw PlanetColumns mineralogy
// (Kokaly et al. 2017 USGS Spectral Library v7), 6.5 K/km lapse rate, channeled snow couloirs contrasting against
// wind-scoured exposed convex rock buttresses, gravitational talus scree fans, and alpine valley meadows.
[[nodiscard]] inline OrogenicSurfaceMatterResult evaluateOrogenicSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const OrogenicGeomorphologyFactors& geomorphology, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double baseTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const double clampedFoliation = sanitizeClampedUnitDouble(geomorphology.foliationPhase);
    const double clampedTalus = sanitizeClampedUnitDouble(geomorphology.talusApronWeight);
    const double clampedCirque = sanitizeClampedUnitDouble(geomorphology.cirqueBowlWeight);
    const double clampedCouloir = sanitizeClampedUnitDouble(geomorphology.couloirConcavity);
    const double clampedButtress = sanitizeClampedUnitDouble(geomorphology.buttressExposure);
    const double clampedBench = sanitizeClampedUnitDouble(geomorphology.structuralBenchMask);

    // 1. 100% data-driven bedrock mineralogy from conserved column composition fractions.
    const double felsicShare = sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double carbonateShare = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double basaltShare = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double compositionTotal = felsicShare + carbonateShare + basaltShare;
    const double normalizedFelsic = compositionTotal > 1.0e-6 ? (felsicShare / compositionTotal) : 0.72;
    const double normalizedCarbonate = compositionTotal > 1.0e-6 ? (carbonateShare / compositionTotal) : 0.06;
    const double normalizedBasalt = compositionTotal > 1.0e-6 ? (basaltShare / compositionTotal) : 0.22;

    const double rockWeatheringNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 48.0,
                                                     worldContext.planetSeed ^ 0x524F434B31ULL);
    const double fineRockFractureNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 14.0,
                                                     worldContext.planetSeed ^ 0x524F434B32ULL);
    const float bandFloat = static_cast<float>(
        std::clamp(0.50 * clampedFoliation + 0.30 * rockWeatheringNoise + 0.20 * fineRockFractureNoise, 0.0, 1.0));
    // Authentic Matterhorn/Swiss Alps dark fractured gneiss & cool crystalline granite (Kokaly et al. 2017 USGS v7)
    // contrasting starkly against dazzling alpine snowpack (0.85 linear) on ledges, saddles, and glacial cirques.
    const float steepRockChiaroscuro =
        static_cast<float>(0.72 + 0.28 * evaluateHermiteSmoothStep(0.42, 0.85, clampedUpwardCosine));
    const glm::vec3 deepGneissCreviceRgb = darkFracturedGneissAlbedoRgb * 0.74f;
    const glm::vec3 warmIronVeinRgb = weatheredMaficRegolithAlbedoRgb * 0.88f;
    const float mineralVeinWeight = static_cast<float>(
        0.22 * evaluateHermiteSmoothStep(0.64, 0.94, rockWeatheringNoise) * (1.0 - clampedUpwardCosine));
    const glm::vec3 rawFelsicRgb =
        (bandFloat < 0.68f ? glm::mix(deepGneissCreviceRgb, darkFracturedGneissAlbedoRgb * 1.05f, bandFloat / 0.68f)
                           : glm::mix(darkFracturedGneissAlbedoRgb * 1.05f, coolFelsicGraniteAlbedoRgb * 0.86f,
                                      (bandFloat - 0.68f) / 0.32f)) *
        steepRockChiaroscuro;
    const glm::vec3 felsicBedrockRgb = glm::mix(rawFelsicRgb, warmIronVeinRgb, mineralVeinWeight);
    const glm::vec3 carbonateBedrockRgb =
        glm::mix(weatheredKarstLimestoneAlbedoRgb, paleLimestoneChalkAlbedoRgb, bandFloat) *
        (0.76f + 0.24f * steepRockChiaroscuro);
    const glm::vec3 maficBedrockRgb =
        glm::mix(freshMaficBasaltAlbedoRgb, weatheredMaficRegolithAlbedoRgb * 0.75f, 0.20f + 0.80f * bandFloat) *
        (0.75f + 0.25f * steepRockChiaroscuro);

    const float gullyCreviceDarkening =
        static_cast<float>(std::clamp(1.0 - 0.24 * clampedCouloir + 0.14 * clampedButtress, 0.72, 1.18));
    const glm::vec3 bedrockAlbedoRgb =
        sanitizeLinearAlbedoRgb((felsicBedrockRgb * static_cast<float>(normalizedFelsic) +
                                 carbonateBedrockRgb * static_cast<float>(normalizedCarbonate) +
                                 maficBedrockRgb * static_cast<float>(normalizedBasalt)) *
                                gullyCreviceDarkening);
    const float bedrockRoughness = static_cast<float>(
        normalizedFelsic * std::lerp(0.86, static_cast<double>(felsicGraniteRoughness), clampedFoliation) +
        normalizedCarbonate * static_cast<double>(limestoneBedrockRoughness) +
        normalizedBasalt * static_cast<double>(freshMaficBasaltRoughness));

    std::uint8_t bedrockMatterClass = volumetricMatterIgneousGranite;
    if (normalizedCarbonate >= normalizedFelsic && normalizedCarbonate >= normalizedBasalt) {
        bedrockMatterClass = volumetricMatterCarbonateLimestone;
    } else if (normalizedBasalt >= normalizedFelsic && normalizedBasalt >= normalizedCarbonate) {
        bedrockMatterClass = volumetricMatterMaficCrystalline;
    }

    // 2. Environmental temperature lapse rate (6.5 K / km) from column elevation reference.
    constexpr double environmentalLapseRateKelvinPerMeter = 0.0065;
    const double localTemperatureKelvin =
        baseTemperatureKelvin - environmentalLapseRateKelvinPerMeter * (queryElevationMeters - baseElevationMeters);

    // 3. Gravitational talus/scree cones resting in the ~26-42 deg cliff-base angle-of-repose window.
    const double talusSlopeWindow = evaluateHermiteSmoothStep(0.70, 0.84, clampedUpwardCosine) *
                                    (1.0 - 0.45 * evaluateHermiteSmoothStep(0.92, 0.99, clampedUpwardCosine));
    const double talusCover = std::clamp(clampedTalus * talusSlopeWindow, 0.0, 1.0);
    const double clastMottle =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 24.0,
                                                     worldContext.planetSeed ^ 0x54414C555331ULL);
    const glm::vec3 screeAlbedoRgb = sanitizeLinearAlbedoRgb(glm::mix(
        bedrockAlbedoRgb * 1.18f, glacialMoraineFlourAlbedoRgb * 0.42f, static_cast<float>(0.34 + 0.28 * clastMottle)));

    glm::vec3 surfaceAlbedoRgb = glm::mix(bedrockAlbedoRgb, screeAlbedoRgb, static_cast<float>(talusCover));
    float surfaceRoughness = std::lerp(bedrockRoughness, 0.90f, static_cast<float>(talusCover));
    std::uint8_t primaryClass = talusCover > 0.45 ? volumetricMatterTalusScree : bedrockMatterClass;
    std::uint8_t secondaryClass = bedrockMatterClass;
    float secondaryBlend = talusCover > 0.45 ? static_cast<float>(1.0 - talusCover) : static_cast<float>(talusCover);

    // 4. Lower warm alpine valley gravel & biosphere-gated alpine tundra/meadow (barren rock when vegetation == 0).
    const double vegetationCarbon = sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter);
    const double vegetationSupply = evaluateHermiteSmoothStep(0.05, 0.45, vegetationCarbon);
    const double warmValleyGate = evaluateHermiteSmoothStep(273.6, 276.8, localTemperatureKelvin);
    const double gentleFloorGate = evaluateHermiteSmoothStep(0.72, 0.86, clampedUpwardCosine);
    const double meadowCover = std::clamp(vegetationSupply * warmValleyGate * gentleFloorGate, 0.0, 1.0);
    if (meadowCover > 1.0e-3) {
        const float meadowLushness = static_cast<float>(
            std::clamp(0.25 + 0.75 * evaluateHermiteSmoothStep(274.8, 278.4, localTemperatureKelvin), 0.0, 1.0));
        const glm::vec3 meadowAlbedoRgb =
            glm::mix(tundraMossLichenAlbedoRgb, humidMeadowGrassAlbedoRgb, meadowLushness);
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, meadowAlbedoRgb, static_cast<float>(meadowCover));
        surfaceRoughness = std::lerp(surfaceRoughness, vegetationGroundcoverRoughness, static_cast<float>(meadowCover));
        if (meadowCover > 0.45) {
            primaryClass = volumetricMatterOrganicTurfMoss;
            secondaryClass = talusCover > 0.35 ? volumetricMatterTalusScree : bedrockMatterClass;
            secondaryBlend = static_cast<float>(1.0 - meadowCover);
        }
    }

    // 5. Channeled snow couloirs & structural ledges vs wind-scoured convex dark rock buttresses.
    const double windScourPerturbation =
        0.044 *
        evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 46.0, worldContext.planetSeed ^ 0x534E4F5731ULL);
    const double thermalSnowCover = 1.0 - evaluateHermiteSmoothStep(270.8, 274.4, localTemperatureKelvin);
    const double authoritativeSnowSupply =
        evaluateHermiteSmoothStep(10.0, 80.0, sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter)) *
        (1.0 - evaluateHermiteSmoothStep(273.0, 275.2, localTemperatureKelvin));
    const double snowClimateWeight = std::clamp(std::max(thermalSnowCover, authoritativeSnowSupply), 0.0, 1.0);
    const double sheerWallSnowCutoff = evaluateHermiteSmoothStep(0.505, 0.60, clampedUpwardCosine);
    const double couloirSnowTrap = 0.24 * clampedCouloir * sheerWallSnowCutoff;
    const double benchSnowTrap = 0.11 * clampedBench * (1.0 - 0.55 * clampedButtress) * sheerWallSnowCutoff;
    const double buttressWindScour = -0.14 * clampedButtress;
    const double slopeSnowRetention =
        evaluateHermiteSmoothStep(0.55, 0.69,
                                  clampedUpwardCosine + windScourPerturbation + 0.11 * clampedCirque + couloirSnowTrap +
                                      benchSnowTrap + buttressWindScour);
    const double snowCover = std::clamp(snowClimateWeight * slopeSnowRetention, 0.0, 1.0);

    if (snowCover > 1.0e-3) {
        const double glacialIceExposure = clampedCirque *
                                          (1.0 - evaluateHermiteSmoothStep(269.0, 272.2, localTemperatureKelvin)) *
                                          evaluateHermiteSmoothStep(0.84, 0.95, clampedUpwardCosine);
        const float blueIceWeight = static_cast<float>(std::clamp(0.32 * glacialIceExposure, 0.0, 0.32));
        const glm::vec3 snowPackAlbedoRgb =
            glm::mix(alpineFineSnowpackAlbedoRgb, compactedGlacialBlueIceAlbedoRgb, blueIceWeight);
        const float snowPackRoughness =
            std::lerp(alpineFineSnowpackRoughness, compactedGlacialBlueIceRoughness, blueIceWeight);
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, snowPackAlbedoRgb, static_cast<float>(snowCover));
        surfaceRoughness = std::lerp(surfaceRoughness, snowPackRoughness, static_cast<float>(snowCover));
        if (snowCover > 0.45) {
            primaryClass = volumetricMatterSnowFirn;
            secondaryClass = blueIceWeight > 0.12f ? volumetricMatterGlacialBlueIce : bedrockMatterClass;
            secondaryBlend = blueIceWeight > 0.12f ? blueIceWeight : static_cast<float>(1.0 - snowCover);
        }
    }

    return OrogenicSurfaceMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.14f, 0.96f),
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        .snowIceCoverFraction = static_cast<float>(snowCover),
        // Keep 0.0 so Band B renders this archetype's exact alpine optics rather than the legacy column-base shell.
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = bandFloat,
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
