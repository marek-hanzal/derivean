#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-volumetric-terrain/constant/VolumetricTerrainConstants.hpp"
#include "terrain-archetypes/constant/ArchetypeConstants.hpp"
#include "terrain-archetypes/fn/InternalArchetypeMath.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionOverhangs.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProfile.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

struct StratifiedIncisionMatterResult {
    glm::vec3 linearAlbedoRgb = fallbackLinearAlbedoRgb;
    float roughness = defaultSolidCrustRoughness;
    float wetnessFraction = 0.0f;
    float temperatureKelvin = static_cast<float>(defaultSurfaceTemperatureKelvin);
    float bareBedrockExposure = 1.0f;
    float stratigraphicBandPhase = 0.5f;
    std::uint8_t primaryMatterClass = surfaceVolumetricTerrain::volumetricMatterSandstoneSedimentary;
    std::uint8_t secondaryMatterClass = surfaceVolumetricTerrain::volumetricMatterShaleFine;
    float secondaryMatterBlend = 0.0f;
};

// Shared Band A/B/C data-driven horizontal stratigraphic coloration & optical attribution (USGS Kokaly et al. 2017 &
// Rye & Holland 1998; docs/credits.md): sun-baked ochre plateau caprock -> pale ivory-cream sandstone rim cliff ->
// terracotta stepped redbeds -> crimson-vermilion precipice with vertical manganese varnish -> olive-buff basal shale
// bench -> dark charcoal-slate crystalline basement cut by dipping feldspar granite ribs.
[[nodiscard]] inline StratifiedIncisionMatterResult evaluateStratifiedIncisionSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    double caprockElevationOffsetMeters, double trunkWallCoordinate, const WorldArchetypeContext& worldContext,
    double talusFanWeight = 0.0, double verticalFluteMask = 0.0) noexcept {
    using namespace surfaceExplorer;
    using namespace surfaceVolumetricTerrain;

    const double baseCaprockMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double baseTemperatureKelvin =
        sanitizeFiniteDouble(worldContext.surfaceTemperatureKelvin, defaultSurfaceTemperatureKelvin);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const double vigor = computeStratifiedIncisionVigor(worldContext);
    const double normalizedDepthScale = 585.0 / std::max(585.0 * vigor, 1.0);

    const double beddingDipMeters =
        evaluateStratifiedBeddingDipOffsetMeters(queryWorldPositionMeters, worldContext.planetSeed);
    const double canonicalDepthMeters =
        std::max(0.0, (baseCaprockMeters + caprockElevationOffsetMeters + beddingDipMeters - queryElevationMeters) *
                          normalizedDepthScale);
    const double coarseThickness = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
    const double fineThickness = sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters);
    const double carbonateThickness = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double sedimentTotal = coarseThickness + fineThickness + carbonateThickness;
    const float carbonateInfluence =
        static_cast<float>(sedimentTotal > 1.0e-6 ? std::clamp(carbonateThickness / sedimentTotal, 0.0, 1.0) : 0.25);
    const float fineShaleInfluence =
        static_cast<float>(sedimentTotal > 1.0e-6 ? std::clamp(fineThickness / sedimentTotal, 0.0, 1.0) : 0.35);
    const float basaltBasementShare = static_cast<float>(sanitizeClampedUnitDouble(worldContext.basaltFraction));
    const float felsicBasementShare = static_cast<float>(sanitizeClampedUnitDouble(worldContext.felsicFraction));
    const float aridityOxidation = static_cast<float>(std::clamp(
        0.45 + 0.55 * evaluateHermiteSmoothStep(0.6, 2.2, sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.5)),
        0.35, 1.0));
    constexpr double twoPi = 2.0 * std::numbers::pi;
    const float bedPhaseFloat =
        static_cast<float>(std::clamp(0.5 + 0.34 * std::sin(twoPi * (canonicalDepthMeters / 11.0)) +
                                          0.16 * std::sin(twoPi * (canonicalDepthMeters / 4.4) + 1.1),
                                      0.0, 1.0));
    const double macroDesertMottle =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 280.0,
                                                     worldContext.planetSeed ^ 0x5354524D30ULL);
    const double slabMottle = 0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 48.0,
                                                                           worldContext.planetSeed ^ 0x5354524D31ULL);
    const double verticalVarnishNoise =
        0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(core::Vector3Double{queryWorldPositionMeters.coordinateX,
                                                                         queryWorldPositionMeters.coordinateY * 0.14,
                                                                         queryWorldPositionMeters.coordinateZ},
                                                     28.0, worldContext.planetSeed ^ 0x5641524E31ULL);

    // 2. Geological formation albedo anchors modulated by conserved provenance (warm sunlit sandstone & limestone).
    const glm::vec3 paleCaprockCliffRgb = glm::mix(
        glm::mix(buffQuartzSandstoneAlbedoRgb, paleLimestoneChalkAlbedoRgb, 0.16f + 0.28f * carbonateInfluence),
        aridLimestoneBuffStrataAlbedoRgb, 0.30f * (1.0f - bedPhaseFloat));
    const glm::vec3 desertTablelandSoilRgb =
        glm::mix(aridSandstoneOchreAlbedoRgb * 0.92f, buffQuartzSandstoneAlbedoRgb * 0.78f,
                 static_cast<float>(0.25 + 0.55 * macroDesertMottle));
    const float flatTablelandMask =
        static_cast<float>((1.0 - evaluateHermiteSmoothStep(10.0, 24.0, canonicalDepthMeters)) *
                           evaluateHermiteSmoothStep(0.88, 0.97, clampedUpwardCosine));
    const glm::vec3 upperRimCaprockRgb =
        glm::mix(paleCaprockCliffRgb, desertTablelandSoilRgb, 0.75f * flatTablelandMask);

    const float redbedMarkerStripe = static_cast<float>(
        evaluateHermiteSmoothStep(0.68, 0.92, 0.5 + 0.5 * std::sin(twoPi * (canonicalDepthMeters / 34.0))));
    const glm::vec3 redbedTerracottaRgb = glm::mix(
        aridSandstoneOchreAlbedoRgb, glm::mix(anoxicDrabSandstoneAlbedoRgb, redbedSandstoneAlbedoRgb, aridityOxidation),
        0.45f + 0.50f * bedPhaseFloat);
    const glm::vec3 redbedCliffRgb =
        glm::mix(redbedTerracottaRgb, buffQuartzSandstoneAlbedoRgb * 0.88f, 0.34f * redbedMarkerStripe);
    const glm::vec3 redbedShaleSlopeRgb =
        glm::mix(aridVariegatedShaleAlbedoRgb, aridSandstoneOchreAlbedoRgb, 0.52f - 0.16f * fineShaleInfluence);
    const glm::vec3 crimsonPrecipiceBaseRgb = glm::mix(
        volumetricIronOxideHematiteBandAlbedoRgb,
        glm::mix(redbedSandstoneAlbedoRgb, aridSandstoneOchreAlbedoRgb, 0.22f + 0.10f * carbonateInfluence), 0.44f);
    const glm::vec3 crimsonPrecipiceRgb =
        glm::mix(crimsonPrecipiceBaseRgb, aridLimestoneBuffStrataAlbedoRgb * 0.90f,
                 static_cast<float>(0.42 * evaluateHermiteSmoothStep(338.0, 358.0, canonicalDepthMeters)));
    const glm::vec3 basalShaleBenchRgb = glm::mix(
        anoxicDrabSandstoneAlbedoRgb * 0.86f, aridVariegatedShaleAlbedoRgb * 0.92f, 0.35f + 0.18f * fineShaleInfluence);
    const glm::vec3 basalBrinkSandstoneRgb =
        glm::mix(aridLimestoneBuffStrataAlbedoRgb, aridSandstoneOchreAlbedoRgb, 0.44f);
    const glm::vec3 basementSchistBaseRgb =
        glm::mix(darkFracturedGneissAlbedoRgb * 0.65f, freshMaficBasaltAlbedoRgb * 1.15f, 0.45f * basaltBasementShare);
    const double veinWarp = 22.0 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 110.0,
                                                                    worldContext.planetSeed ^ 0x5645494EULL);
    const double veinPhase = 0.5 + 0.5 * std::sin(twoPi * ((queryWorldPositionMeters.coordinateX + veinWarp) * 0.011 +
                                                           canonicalDepthMeters * 0.024));
    const glm::vec3 crystallineBasementRgb = glm::mix(
        basementSchistBaseRgb, warmFeldsparGraniteAlbedoRgb * 0.92f,
        static_cast<float>(evaluateHermiteSmoothStep(0.85, 0.97, veinPhase) * (0.35 + 0.65 * felsicBasementShare)));

    // 3. Smooth stratigraphic horizon blending along exact differential-erosion contacts.
    const float toRedbeds = static_cast<float>(evaluateHermiteSmoothStep(84.0, 96.0, canonicalDepthMeters));
    const float toPrecipice = static_cast<float>(evaluateHermiteSmoothStep(214.0, 228.0, canonicalDepthMeters));
    const float toBasalBench = static_cast<float>(evaluateHermiteSmoothStep(354.0, 368.0, canonicalDepthMeters));
    const float toBasalBrink = static_cast<float>(evaluateHermiteSmoothStep(418.0, 428.0, canonicalDepthMeters));
    const float toBasement = static_cast<float>(evaluateHermiteSmoothStep(438.0, 452.0, canonicalDepthMeters));

    const float gentleSlopeBlend = static_cast<float>(evaluateHermiteSmoothStep(0.76, 0.94, clampedUpwardCosine));
    const float coalescingFanWeight = static_cast<float>(sanitizeClampedUnitDouble(talusFanWeight));
    const float jointFluteIntensity = static_cast<float>(sanitizeClampedUnitDouble(verticalFluteMask));
    const glm::vec3 fallenTalusClastRgb =
        glm::mix(crimsonPrecipiceBaseRgb, aridSandstoneOchreAlbedoRgb, static_cast<float>(0.32 + 0.42 * slabMottle));
    const glm::vec3 redbedBlendedRgb = glm::mix(glm::mix(redbedCliffRgb, redbedShaleSlopeRgb, 0.62f * gentleSlopeBlend),
                                                fallenTalusClastRgb, 0.48f * coalescingFanWeight * gentleSlopeBlend);
    const float cliffBaseTalus = static_cast<float>(
        std::clamp(std::max(evaluateHermiteSmoothStep(354.0, 368.0, canonicalDepthMeters) *
                                (1.0 - evaluateHermiteSmoothStep(380.0, 416.0, canonicalDepthMeters)) *
                                evaluateHermiteSmoothStep(0.72, 0.95, clampedUpwardCosine),
                            static_cast<double>(coalescingFanWeight) * 0.92),
                   0.0, 1.0));
    const glm::vec3 benchWithTalusRgb = glm::mix(basalShaleBenchRgb, fallenTalusClastRgb, 0.72f * cliffBaseTalus);

    glm::vec3 surfaceAlbedoRgb = upperRimCaprockRgb;
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, redbedBlendedRgb, toRedbeds);
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, crimsonPrecipiceRgb, toPrecipice);
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, benchWithTalusRgb, toBasalBench);
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, basalBrinkSandstoneRgb, toBasalBrink);
    surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, crystallineBasementRgb, toBasement);

    const float steepCliffMask = static_cast<float>(1.0 - evaluateHermiteSmoothStep(0.45, 0.78, clampedUpwardCosine));
    const float varnishBandMask =
        static_cast<float>(evaluateHermiteSmoothStep(16.0, 38.0, canonicalDepthMeters) *
                           (1.0 - evaluateHermiteSmoothStep(348.0, 372.0, canonicalDepthMeters)));
    const float varnishStreaking = static_cast<float>(evaluateHermiteSmoothStep(0.50, 0.86, verticalVarnishNoise)) *
                                   (0.72f + 0.58f * jointFluteIntensity);
    surfaceAlbedoRgb *= (1.0f - std::min(0.42f, 0.28f * steepCliffMask * varnishBandMask * varnishStreaking +
                                                    0.14f * jointFluteIntensity * steepCliffMask)) *
                        static_cast<float>(0.92 + 0.14 * slabMottle);
    float surfaceRoughness = std::lerp(aridSandstoneOchreRoughness, limestoneBedrockRoughness,
                                       0.5f * (1.0f - toRedbeds) + 0.5f * toPrecipice * (1.0f - toBasalBench));
    surfaceRoughness = std::lerp(surfaceRoughness, 0.93f, 0.75f * coalescingFanWeight);
    if (toBasement > 0.5f) {
        surfaceRoughness = std::lerp(surfaceRoughness, felsicGraniteRoughness, toBasement);
    }
    // 5. Recessed basal channel wet stream ribbon & damp riparian cobble wash (zero floating fluid triangles).
    float wetnessFraction = 0.0f;
    const bool hasFluvialRunoff = sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond) > 12.0 ||
                                  sanitizeClampedUnitDouble(worldContext.poreMoistureFraction) > 0.10;
    if (hasFluvialRunoff && canonicalDepthMeters > 540.0) {
        const float floorFlatness = static_cast<float>(evaluateHermiteSmoothStep(0.84, 0.97, clampedUpwardCosine));
        const float streamCoreMask =
            static_cast<float>(1.0 - evaluateHermiteSmoothStep(0.032, 0.050, trunkWallCoordinate)) * floorFlatness;
        const float dampBankMask =
            static_cast<float>(1.0 - evaluateHermiteSmoothStep(0.046, 0.072, trunkWallCoordinate)) * floorFlatness;
        const glm::vec3 dampCobbleRgb =
            glm::mix(aridSandstoneOchreAlbedoRgb * 0.45f, darkFracturedGneissAlbedoRgb * 0.65f, 0.55f);
        const glm::vec3 recessedStreamRgb = glm::mix(glm::vec3{0.045f, 0.195f, 0.225f},
                                                     glm::vec3{0.095f, 0.285f, 0.295f}, static_cast<float>(slabMottle));
        surfaceAlbedoRgb =
            glm::mix(glm::mix(surfaceAlbedoRgb, dampCobbleRgb, dampBankMask), recessedStreamRgb, streamCoreMask);
        surfaceRoughness = std::lerp(std::lerp(surfaceRoughness, 0.35f, dampBankMask), 0.07f, streamCoreMask);
        wetnessFraction = std::clamp(std::max(0.65f * dampBankMask, streamCoreMask), 0.0f, 1.0f);
    }

    // 6. Matter class attribution per stratigraphic tier + biosphere-gated arid pinyon-sagebrush plateau scrub.
    const StratifiedIncisionMatterClassAssignment matterClasses = selectStratifiedIncisionTierMatterClasses(
        canonicalDepthMeters, gentleSlopeBlend, cliffBaseTalus, coalescingFanWeight, basaltBasementShare);
    std::uint8_t primaryClass = matterClasses.primaryMatterClass;
    std::uint8_t secondaryClass = matterClasses.secondaryMatterClass;
    float secondaryBlend = matterClasses.secondaryMatterBlend;

    const double vegetationSupply = evaluateHermiteSmoothStep(
        0.04, 0.28, sanitizeNonNegativeDouble(worldContext.vegetationCarbonKilogramsPerSquareMeter));
    const double scrubSignal =
        0.65 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 55.0,
                                                             worldContext.planetSeed ^ 0x534352554231ULL)) +
        0.35 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 18.0,
                                                             worldContext.planetSeed ^ 0x534352554232ULL));
    const float scrubCover =
        static_cast<float>(std::clamp(0.82 * vegetationSupply * static_cast<double>(flatTablelandMask) *
                                          evaluateHermiteSmoothStep(0.32, 0.72, scrubSignal),
                                      0.0, 0.80));
    if (scrubCover > 1.0e-3f) {
        const glm::vec3 aridScrubRgb =
            glm::mix(borealConiferCanopyAlbedoRgb * 1.35f, semiAridSteppeGrassAlbedoRgb * 0.85f,
                     static_cast<float>(evaluateHermiteSmoothStep(0.30, 0.80, slabMottle)));
        surfaceAlbedoRgb = glm::mix(surfaceAlbedoRgb, aridScrubRgb, scrubCover);
        surfaceRoughness = std::lerp(surfaceRoughness, vegetationGroundcoverRoughness, scrubCover);
        if (scrubCover > 0.45f) {
            primaryClass = volumetricMatterOrganicTurfMoss;
            secondaryClass = volumetricMatterCarbonateLimestone;
            secondaryBlend = 1.0f - scrubCover;
        }
    }

    const double localTemperatureKelvin = baseTemperatureKelvin - 0.0065 * (queryElevationMeters - baseCaprockMeters);
    return StratifiedIncisionMatterResult{
        .linearAlbedoRgb = sanitizeLinearAlbedoRgb(surfaceAlbedoRgb),
        .roughness = std::clamp(surfaceRoughness, 0.09f, 0.96f),
        .wetnessFraction = wetnessFraction,
        .temperatureKelvin = static_cast<float>(std::max(localTemperatureKelvin, 50.0)),
        // Keep 0.0 so Band B renders this archetype's exact stratigraphy rather than the legacy column-base shell.
        .bareBedrockExposure = 0.0f,
        .stratigraphicBandPhase = bedPhaseFloat,
        .primaryMatterClass = primaryClass,
        .secondaryMatterClass = secondaryClass,
        .secondaryMatterBlend = std::clamp(secondaryBlend, 0.0f, 1.0f),
    };
}

} // namespace derivean::engine::terrainArchetypes::detail
