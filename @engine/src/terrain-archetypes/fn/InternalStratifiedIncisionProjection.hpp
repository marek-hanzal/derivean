#pragma once

#include "surface-relief/constant/GeologicalMaterialOpticsConstants.hpp"
#include "surface-relief/constant/SurfaceMatterClassConstants.hpp"
#include "terrain-archetypes/fn/InternalMatterOpticalProjection.hpp"
#include "terrain-archetypes/fn/InternalStratifiedIncisionProfile.hpp"
#include "terrain-archetypes/schema/ArchetypeSurfaceMatterSample.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/common.hpp>
#include <glm/vec3.hpp>
#include <numbers>

namespace derivean::engine::terrainArchetypes::detail {

// Layer 5 projection for stratified fluvial incision composing a 6-formation sedimentary depth-contact column with
// Layer 4 shared manganese desert varnish, wet channel/cobble wash, and biosphere-gated arid plateau scrub.
[[nodiscard]] inline ArchetypeSurfaceMatterSample projectStratifiedIncisionSurfaceMatter(
    const core::Vector3Double& queryWorldPositionMeters, double queryElevationMeters, double upwardNormalCosine,
    double caprockElevationOffsetMeters, double trunkWallCoordinate, const WorldArchetypeContext& worldContext,
    double talusFanWeight = 0.0, double verticalFluteMask = 0.0) noexcept {
    using namespace surfaceExplorer;

    const double baseCaprockMeters = sanitizeFiniteDouble(worldContext.elevationMeters, 0.0);
    const double localTemperatureKelvin = evaluateLapseRateTemperatureKelvin(worldContext, queryElevationMeters);
    const double clampedUpwardCosine = std::clamp(sanitizeFiniteDouble(upwardNormalCosine, 1.0), -1.0, 1.0);
    const double vigor = computeStratifiedIncisionVigor(worldContext);
    const double canonicalDepthMeters =
        std::max(0.0, (baseCaprockMeters + caprockElevationOffsetMeters +
                       14.0 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 240.0,
                                                               worldContext.planetSeed ^ 0x535452444950ULL) -
                       queryElevationMeters) *
                          (585.0 / std::max(585.0 * vigor, 1.0)));

    const double coarseThickness = sanitizeNonNegativeDouble(worldContext.coarseSiliciclasticThicknessMeters);
    const double fineThickness = sanitizeNonNegativeDouble(worldContext.fineSiliciclasticThicknessMeters);
    const double carbonateThickness = sanitizeNonNegativeDouble(worldContext.carbonateThicknessMeters);
    const double sedimentTotal = coarseThickness + fineThickness + carbonateThickness;
    const float carbonateInfluence =
        static_cast<float>(sedimentTotal > 1.0e-6 ? std::clamp(carbonateThickness / sedimentTotal, 0.0, 1.0) : 0.25);
    const float fineShaleInfluence =
        static_cast<float>(sedimentTotal > 1.0e-6 ? std::clamp(fineThickness / sedimentTotal, 0.0, 1.0) : 0.35);
    const float basaltShare = static_cast<float>(sanitizeClampedUnitDouble(worldContext.basaltFraction));
    const float felsicShare = static_cast<float>(sanitizeClampedUnitDouble(worldContext.felsicFraction));
    const float aridityOxidation = static_cast<float>(std::clamp(
        0.45 + 0.55 * evaluateHermiteSmoothStep(0.6, 2.2, sanitizeFiniteDouble(worldContext.budykoAridityIndex, 1.5)),
        0.35, 1.0));

    constexpr double twoPi = 2.0 * std::numbers::pi;
    const float bedPhaseFloat =
        static_cast<float>(std::clamp(0.5 + 0.34 * std::sin(twoPi * (canonicalDepthMeters / 11.0)) +
                                          0.16 * std::sin(twoPi * (canonicalDepthMeters / 4.4) + 1.1),
                                      0.0, 1.0));
    const MultiScaleSurfaceNoiseSample noise =
        sampleThreeScaleSurfaceNoise(queryWorldPositionMeters, worldContext.planetSeed, 280.0, 48.0, 18.0,
                                     0x5354524D30ULL, 0x5354524D31ULL, 0x534352554232ULL);
    const double verticalVarnishNoise =
        sampleVerticalStreakNoise(queryWorldPositionMeters, 0.14, 28.0, worldContext.planetSeed ^ 0x5641524E31ULL);

    // Local exception: 6-formation stratigraphic contact table coupled to exact differential-erosion staircase depths.
    // Generalizing this 6-contact oxidized succession into a 3-mineral blend would break formation-to-cliff alignment.
    const float flatTablelandMask =
        static_cast<float>((1.0 - evaluateHermiteSmoothStep(10.0, 24.0, canonicalDepthMeters)) *
                           evaluateHermiteSmoothStep(0.88, 0.97, clampedUpwardCosine));
    const glm::vec3 upperRimCaprockRgb =
        glm::mix(glm::mix(glm::mix(buffQuartzSandstoneAlbedoRgb, paleLimestoneChalkAlbedoRgb,
                                   0.16f + 0.28f * carbonateInfluence),
                          aridLimestoneBuffStrataAlbedoRgb, 0.30f * (1.0f - bedPhaseFloat)),
                 glm::mix(aridSandstoneOchreAlbedoRgb * 0.92f, buffQuartzSandstoneAlbedoRgb * 0.78f,
                          static_cast<float>(0.25 + 0.55 * noise.coarse)),
                 0.75f * flatTablelandMask);
    const glm::vec3 redbedCliffRgb = glm::mix(
        glm::mix(aridSandstoneOchreAlbedoRgb,
                 glm::mix(anoxicDrabSandstoneAlbedoRgb, redbedSandstoneAlbedoRgb, aridityOxidation),
                 0.45f + 0.50f * bedPhaseFloat),
        buffQuartzSandstoneAlbedoRgb * 0.88f,
        static_cast<float>(
            0.34 * evaluateHermiteSmoothStep(0.68, 0.92, 0.5 + 0.5 * std::sin(twoPi * (canonicalDepthMeters / 34.0)))));
    const glm::vec3 crimsonBaseRgb = glm::mix(
        ironOxideHematiteBandAlbedoRgb,
        glm::mix(redbedSandstoneAlbedoRgb, aridSandstoneOchreAlbedoRgb, 0.22f + 0.10f * carbonateInfluence), 0.44f);
    const glm::vec3 crimsonPrecipiceRgb =
        glm::mix(crimsonBaseRgb, aridLimestoneBuffStrataAlbedoRgb * 0.90f,
                 static_cast<float>(0.42 * evaluateHermiteSmoothStep(338.0, 358.0, canonicalDepthMeters)));
    const double veinWarp = 22.0 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 110.0,
                                                                    worldContext.planetSeed ^ 0x5645494EULL);
    const glm::vec3 crystallineBasementRgb = glm::mix(
        glm::mix(darkFracturedGneissAlbedoRgb * 0.65f, freshMaficBasaltAlbedoRgb * 1.15f, 0.45f * basaltShare),
        warmFeldsparGraniteAlbedoRgb * 0.92f,
        static_cast<float>(evaluateHermiteSmoothStep(
                               0.85, 0.97,
                               0.5 + 0.5 * std::sin(twoPi * ((queryWorldPositionMeters.coordinateX + veinWarp) * 0.011 +
                                                             canonicalDepthMeters * 0.024))) *
                           (0.35 + 0.65 * felsicShare)));

    const float toRedbeds = static_cast<float>(evaluateHermiteSmoothStep(84.0, 96.0, canonicalDepthMeters));
    const float toPrecipice = static_cast<float>(evaluateHermiteSmoothStep(214.0, 228.0, canonicalDepthMeters));
    const float toBasalBench = static_cast<float>(evaluateHermiteSmoothStep(354.0, 368.0, canonicalDepthMeters));
    const float toBasalBrink = static_cast<float>(evaluateHermiteSmoothStep(418.0, 428.0, canonicalDepthMeters));
    const float toBasement = static_cast<float>(evaluateHermiteSmoothStep(438.0, 452.0, canonicalDepthMeters));
    const float gentleSlopeBlend = static_cast<float>(evaluateHermiteSmoothStep(0.76, 0.94, clampedUpwardCosine));
    const float fanWeight = static_cast<float>(sanitizeClampedUnitDouble(talusFanWeight));
    const float fluteIntensity = static_cast<float>(sanitizeClampedUnitDouble(verticalFluteMask));
    const glm::vec3 fallenTalusRgb =
        glm::mix(crimsonBaseRgb, aridSandstoneOchreAlbedoRgb, static_cast<float>(0.32 + 0.42 * noise.medium));
    const float cliffBaseTalus = static_cast<float>(
        std::clamp(std::max(evaluateHermiteSmoothStep(354.0, 368.0, canonicalDepthMeters) *
                                (1.0 - evaluateHermiteSmoothStep(380.0, 416.0, canonicalDepthMeters)) *
                                evaluateHermiteSmoothStep(0.72, 0.95, clampedUpwardCosine),
                            static_cast<double>(fanWeight) * 0.92),
                   0.0, 1.0));

    glm::vec3 strataAlbedo =
        glm::mix(upperRimCaprockRgb,
                 glm::mix(glm::mix(redbedCliffRgb,
                                   glm::mix(aridVariegatedShaleAlbedoRgb, aridSandstoneOchreAlbedoRgb,
                                            0.52f - 0.16f * fineShaleInfluence),
                                   0.62f * gentleSlopeBlend),
                          fallenTalusRgb, 0.48f * fanWeight * gentleSlopeBlend),
                 toRedbeds);
    strataAlbedo = glm::mix(strataAlbedo, crimsonPrecipiceRgb, toPrecipice);
    strataAlbedo = glm::mix(strataAlbedo,
                            glm::mix(glm::mix(anoxicDrabSandstoneAlbedoRgb * 0.86f,
                                              aridVariegatedShaleAlbedoRgb * 0.92f, 0.35f + 0.18f * fineShaleInfluence),
                                     fallenTalusRgb, 0.72f * cliffBaseTalus),
                            toBasalBench);
    strataAlbedo = glm::mix(
        strataAlbedo, glm::mix(aridLimestoneBuffStrataAlbedoRgb, aridSandstoneOchreAlbedoRgb, 0.44f), toBasalBrink);
    strataAlbedo = glm::mix(strataAlbedo, crystallineBasementRgb, toBasement);

    float strataRoughness = std::lerp(std::lerp(aridSandstoneOchreRoughness, limestoneBedrockRoughness,
                                                0.5f * (1.0f - toRedbeds) + 0.5f * toPrecipice * (1.0f - toBasalBench)),
                                      0.93f, 0.75f * fanWeight);
    if (toBasement > 0.5f) {
        strataRoughness = std::lerp(strataRoughness, felsicGraniteRoughness, toBasement);
    }
    std::uint8_t primaryMatterClass = surfaceMatterClassSandstoneSedimentary;
    std::uint8_t secondaryMatterClass = surfaceMatterClassShaleFine;
    float secondaryMatterBlend = 0.22f;
    if (canonicalDepthMeters > 438.0) {
        primaryMatterClass =
            basaltShare > 0.50f ? surfaceMatterClassMaficCrystalline : surfaceMatterClassIgneousGranite;
        secondaryMatterClass = surfaceMatterClassIgneousGranite;
        secondaryMatterBlend = 0.25f;
    } else if (cliffBaseTalus > 0.45f || fanWeight > 0.45f) {
        primaryMatterClass = surfaceMatterClassTalusScree;
        secondaryMatterClass = surfaceMatterClassSandstoneSedimentary;
        secondaryMatterBlend = 0.35f;
    } else if (canonicalDepthMeters < 84.0) {
        primaryMatterClass = surfaceMatterClassCarbonateLimestone;
        secondaryMatterClass = surfaceMatterClassSandstoneSedimentary;
        secondaryMatterBlend = 0.30f;
    } else if (gentleSlopeBlend > 0.55f) {
        primaryMatterClass = surfaceMatterClassShaleFine;
        secondaryMatterClass = surfaceMatterClassSandstoneSedimentary;
        secondaryMatterBlend = 0.35f;
    }
    ArchetypeSurfaceMatterSample surface{
        .linearAlbedoRgb = strataAlbedo,
        .roughness = strataRoughness,
        .stratigraphicBandPhase = bedPhaseFloat,
        .primaryMatterClass = primaryMatterClass,
        .secondaryMatterClass = secondaryMatterClass,
        .secondaryMatterBlend = secondaryMatterBlend,
    };

    applySteepWallWeatheringOverlay(
        surface, SteepWallWeatheringSpecification{
                     .upwardNormalCosine = clampedUpwardCosine,
                     .steepSlopeLowerCosine = 0.45,
                     .steepSlopeUpperCosine = 0.78,
                     .verticalZoneGate = evaluateHermiteSmoothStep(16.0, 38.0, canonicalDepthMeters) *
                                         (1.0 - evaluateHermiteSmoothStep(348.0, 372.0, canonicalDepthMeters)),
                     .patinaIntensity = evaluateHermiteSmoothStep(0.50, 0.86, verticalVarnishNoise) *
                                        (0.72 + 0.58 * static_cast<double>(fluteIntensity)),
                     .useMultiplicativeDarkening = true,
                     .primaryStrength = 0.28f,
                     .extraSteepDarkening = 0.14f * fluteIntensity,
                     .maximumDarkeningFraction = 0.42f,
                 });
    surface.linearAlbedoRgb *= static_cast<float>(0.92 + 0.14 * noise.medium);

    if ((sanitizeNonNegativeDouble(worldContext.runoffDischargeCubicMetersPerSecond) > 12.0 ||
         sanitizeClampedUnitDouble(worldContext.poreMoistureFraction) > 0.10) &&
        canonicalDepthMeters > 540.0) {
        const double floorFlatness = evaluateHermiteSmoothStep(0.84, 0.97, clampedUpwardCosine);
        overlaySurficialWetZone(
            surface, (1.0 - evaluateHermiteSmoothStep(0.046, 0.072, trunkWallCoordinate)) * floorFlatness,
            glm::mix(aridSandstoneOchreAlbedoRgb * 0.45f, darkFracturedGneissAlbedoRgb * 0.65f, 0.55f), 0.35f, 0.65f,
            true);
        overlaySurficialWetZone(surface,
                                (1.0 - evaluateHermiteSmoothStep(0.032, 0.050, trunkWallCoordinate)) * floorFlatness,
                                glm::mix(glm::vec3{0.045f, 0.195f, 0.225f}, glm::vec3{0.095f, 0.285f, 0.295f},
                                         static_cast<float>(noise.medium)),
                                0.07f, 1.0f, true);
    }

    const double scrubSignal =
        0.65 * (0.5 + 0.5 * evaluateSmoothLatticeNoiseSigned(queryWorldPositionMeters, 55.0,
                                                             worldContext.planetSeed ^ 0x534352554231ULL)) +
        0.35 * noise.fine;
    overlayBiosphereGroundcover(
        surface,
        std::clamp(0.82 * static_cast<double>(flatTablelandMask) * evaluateHermiteSmoothStep(0.32, 0.72, scrubSignal),
                   0.0, 0.80),
        evaluateBiosphereSupplyFraction(worldContext, 0.04, 0.28),
        glm::mix(borealConiferCanopyAlbedoRgb * 1.35f, semiAridSteppeGrassAlbedoRgb * 0.85f,
                 static_cast<float>(evaluateHermiteSmoothStep(0.30, 0.80, noise.medium))),
        vegetationGroundcoverRoughness, surfaceMatterClassCarbonateLimestone);
    finalizeArchetypeSurfaceMatterSample(surface, localTemperatureKelvin, 0.09f, 0.96f);
    return surface;
}

} // namespace derivean::engine::terrainArchetypes::detail
