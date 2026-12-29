#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalBolideImpactField.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct BolideImpactMatterResult {
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = 0.88f;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    float snowIceCoverFraction = 0.0f;
    float bareBedrockExposure = 0.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterMaficCrystalline;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterTalusScree;
    float secondaryMatterBlend = 0.0f;
};

// 100% data-driven impact crater surface matter & optical attribution from authoritative WorldArchetypeContext
// mineralogy (basalt / felsic / carbonate fractions) + physical crater morphology:
//   - Shock-excavated bright fractured bedrock along steep inner rim scarps, central peak spires, and radial ridge
//   crests.
//   - Angular impact breccia & talus debris aprons in radial slump chutes and at inner terrace feet.
//   - Darker impact-gardened fine regolith blanket across crater floors and inter-crater plains, brightened along fresh
//     radial ejecta rays (Kokaly et al. 2017 USGS Spectral Library v7; Melosh 1989; docs/credits.md).
[[nodiscard]] inline BolideImpactMatterResult evaluateBolideImpactSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    const BolideImpactPointSample& pointSample, const WorldArchetypeContext& worldContext) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseElevationMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double baseTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double localTemperatureKelvin = baseTemperatureKelvin - 0.0065 * (queryElevationMeters - baseElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const std::uint64_t seed = worldContext.planetSeed;

    // 1. Conserved mineralogical composition shares from authoritative column state (zero hardcoded material branches).
    const double basaltShare = sanitizeClampedUnitDouble(worldContext.basaltFraction);
    const double felsicShare = sanitizeClampedUnitDouble(worldContext.felsicFraction);
    const double carbonateShare = sanitizeClampedUnitDouble(worldContext.carbonateFraction);
    const double compositionTotal = basaltShare + felsicShare + carbonateShare;
    const double normalizedBasalt = compositionTotal > 1.0e-6 ? (basaltShare / compositionTotal) : 0.55;
    const double normalizedFelsic = compositionTotal > 1.0e-6 ? (felsicShare / compositionTotal) : 0.43;
    const double normalizedCarbonate = compositionTotal > 1.0e-6 ? (carbonateShare / compositionTotal) : 0.02;

    const double macroVariationNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 155.0, seed ^ 0x424D415431ULL);
    const double mesoBrecciaNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 38.0, seed ^ 0x424D415432ULL);
    const double fineGrainNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 11.5, seed ^ 0x424D415433ULL);
    // Subtle warped shock-breccia tonal mottling (avoids regular horizontal zebra stripes on steep crater walls).
    const double warpedStrataPhase =
        0.5 + 0.5 * std::sin(2.0 * std::numbers::pi * ((queryElevationMeters - baseElevationMeters) / 68.0) +
                             3.8 * macroVariationNoise + 1.4 * mesoBrecciaNoise);
    const float bandPhase = static_cast<float>(std::clamp(0.16 * warpedStrataPhase + 0.44 * mesoBrecciaNoise +
                                                              0.26 * fineGrainNoise + 0.14 * macroVariationNoise,
                                                          0.0, 1.0));

    // Parent crystalline/lithic bedrock linear albedos anchored to USGS Spectral Library v7.
    const glm::vec3 freshMaficBedrockRgb =
        glm::mix(freshMaficBasaltAlbedoRgb * 1.55f, andesiticTuffAlbedoRgb * 0.80f, 0.25f + 0.65f * bandPhase);
    const glm::vec3 freshFelsicBedrockRgb =
        glm::mix(coolFelsicGraniteAlbedoRgb * 1.02f, alpineLeucograniteAlbedoRgb * 1.28f, 0.28f + 0.65f * bandPhase);
    const glm::vec3 freshCarbonateBedrockRgb =
        glm::mix(weatheredKarstLimestoneAlbedoRgb, paleLimestoneChalkAlbedoRgb, 0.35f + 0.55f * bandPhase);
    const glm::vec3 freshBedrockAlbedoRgb =
        sanitizeLinearAlbedoRgb(freshMaficBedrockRgb * static_cast<float>(normalizedBasalt) +
                                freshFelsicBedrockRgb * static_cast<float>(normalizedFelsic) +
                                freshCarbonateBedrockRgb * static_cast<float>(normalizedCarbonate));

    // Impact-gardened fine regolith blanket: darkened by micrometeorite space-weathering/comminution on flat plains
    // and crater floors so bright sunlit inner scarps & rocky radial spurs pop crisply against dark regolith basins.
    const glm::vec3 maficRegolithRgb =
        glm::mix(freshMaficBasaltAlbedoRgb * 1.08f, weatheredMaficRegolithAlbedoRgb * 0.78f,
                 static_cast<float>(0.28 + 0.52 * macroVariationNoise));
    const glm::vec3 felsicRegolithRgb =
        glm::mix(darkFracturedGneissAlbedoRgb * 1.05f, glacialMoraineFlourAlbedoRgb * 0.74f,
                 static_cast<float>(0.24 + 0.56 * macroVariationNoise));
    const glm::vec3 carbonateRegolithRgb =
        glm::mix(weatheredKarstLimestoneAlbedoRgb * 0.72f, paleLimestoneChalkAlbedoRgb * 0.76f,
                 static_cast<float>(0.30 + 0.50 * macroVariationNoise));
    const glm::vec3 gardenedRegolithBaseRgb =
        sanitizeLinearAlbedoRgb(maficRegolithRgb * static_cast<float>(normalizedBasalt) +
                                felsicRegolithRgb * static_cast<float>(normalizedFelsic) +
                                carbonateRegolithRgb * static_cast<float>(normalizedCarbonate));

    // Dominant parent bedrock volumetric matter class selected purely from authoritative mineral fractions.
    std::uint8_t bedrockMatterClass = volumetricMatterMaficCrystalline;
    if (normalizedCarbonate >= normalizedFelsic && normalizedCarbonate >= normalizedBasalt) {
        bedrockMatterClass = volumetricMatterCarbonateLimestone;
    } else if (normalizedFelsic >= normalizedBasalt && normalizedFelsic >= normalizedCarbonate) {
        bedrockMatterClass = volumetricMatterIgneousGranite;
    }
    const std::uint8_t regolithMatterClass =
        (sanitizeNonNegativeDouble(worldContext.soilThicknessMeters) > 0.35 || normalizedFelsic >= 0.45)
            ? volumetricMatterSoilClayLoam
            : volumetricMatterSandAeolian;

    // 2. Physical morphology masks: steep exposed rim/peak bedrock, slump-chute talus breccia, and crater-floor
    // regolith.
    const double steepnessExposure = 1.0 - evaluateHermiteSmoothStep(0.68, 0.90, clampedUpwardCosine);
    const double bedrockMask =
        std::clamp(std::max({steepnessExposure, 0.88 * pointSample.rimScarpMask, 0.92 * pointSample.centralUpliftMask,
                             0.68 * pointSample.radialRidgeCrestMask * (0.45 + 0.55 * steepnessExposure)}) *
                       (1.0 - 0.82 * pointSample.craterFloorMask),
                   0.0, 1.0);
    const double talusSlopeWindow = evaluateHermiteSmoothStep(0.62, 0.84, clampedUpwardCosine) *
                                    (1.0 - 0.45 * evaluateHermiteSmoothStep(0.94, 0.995, clampedUpwardCosine));
    const double talusMask = std::clamp((0.85 * pointSample.slumpChuteTalusMask + 0.55 * pointSample.terraceBenchMask) *
                                            talusSlopeWindow * (1.0 - 0.55 * bedrockMask),
                                        0.0, 1.0);

    // Subtle crater-floor darkening from ponded fine impact melt/breccia sheet + bright shock-excavated ejecta rays.
    const float floorDarkening = static_cast<float>(1.0 - 0.22 * pointSample.craterFloorMask);
    const glm::vec3 freshRayHighlightRgb = sanitizeLinearAlbedoRgb(freshBedrockAlbedoRgb * 1.24f);
    glm::vec3 surfaceAlbedoRgb = gardenedRegolithBaseRgb * floorDarkening;
    surfaceAlbedoRgb =
        glm::mix(surfaceAlbedoRgb, freshRayHighlightRgb,
                 static_cast<float>(0.42 * pointSample.freshEjectaRayMask * (0.55 + 0.45 * fineGrainNoise)));

    const glm::vec3 brecciaTalusAlbedoRgb =
        sanitizeLinearAlbedoRgb(glm::mix(gardenedRegolithBaseRgb * 0.96f, freshBedrockAlbedoRgb * 1.06f,
                                         static_cast<float>(0.35 + 0.40 * mesoBrecciaNoise)));
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, brecciaTalusAlbedoRgb, static_cast<float>(talusMask));
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, freshBedrockAlbedoRgb * (1.06f + 0.14f * bandPhase),
                                static_cast<float>(bedrockMask));
    surfaceAlbedoRgb *= static_cast<float>(0.88 + 0.14 * mesoBrecciaNoise + 0.10 * fineGrainNoise);

    float surfaceRoughness = std::lerp(0.93f, 0.88f, static_cast<float>(talusMask));
    surfaceRoughness = std::lerp(surfaceRoughness, 0.80f, static_cast<float>(bedrockMask));

    std::uint8_t primaryClass = regolithMatterClass;
    std::uint8_t secondaryClass = volumetricMatterTalusScree;
    float secondaryBlend = static_cast<float>(std::clamp(talusMask + 0.35 * bedrockMask, 0.0, 1.0));
    if (bedrockMask >= 0.48) {
        primaryClass = bedrockMatterClass;
        secondaryClass = talusMask > 0.25 ? volumetricMatterTalusScree : regolithMatterClass;
        secondaryBlend = static_cast<float>(std::clamp(1.0 - bedrockMask, 0.0, 1.0));
    } else if (talusMask >= 0.38) {
        primaryClass = volumetricMatterTalusScree;
        secondaryClass = bedrockMask > 0.20 ? bedrockMatterClass : regolithMatterClass;
        secondaryBlend = static_cast<float>(std::clamp(1.0 - talusMask, 0.0, 1.0));
    }

    // 3. Authoritative cold frost/ice dusting only when column truly carries frozen water mass below freezing.
    const double snowSupply =
        evaluateHermiteSmoothStep(10.0, 120.0, sanitizeNonNegativeDouble(worldContext.snowMassKilogramsPerSquareMeter));
    const double iceSupply =
        evaluateHermiteSmoothStep(0.05, 0.35, sanitizeClampedUnitDouble(worldContext.surfaceIceFraction));
    const double thermalFreezeGate = 1.0 - evaluateHermiteSmoothStep(266.0, 273.0, localTemperatureKelvin);
    const double flatFrostTrap = evaluateHermiteSmoothStep(0.76, 0.92, clampedUpwardCosine);
    const double frostCover = std::clamp(std::max(snowSupply, iceSupply) * thermalFreezeGate * flatFrostTrap, 0.0, 1.0);
    if (frostCover > 1.0e-3) {
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, alpineFineSnowpackAlbedoRgb, static_cast<float>(frostCover));
        surfaceRoughness = std::lerp(surfaceRoughness, alpineFineSnowpackRoughness, static_cast<float>(frostCover));
        if (frostCover > 0.50) {
            primaryClass = volumetricMatterSnowFirn;
            secondaryClass = bedrockMatterClass;
            secondaryBlend = static_cast<float>(1.0 - frostCover);
        }
    }

    return BolideImpactMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.45f, 0.96f),
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        .snowIceCoverFraction = static_cast<float>(frostCover),
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = bandPhase,
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
