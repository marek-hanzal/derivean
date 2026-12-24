#pragma once

#include "surface-relief/fn/ApplyLocalFlowOverlayToSurfaceSample.hpp"
#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test {

// Verifies shoreline SWE submergence clamping, dry upland rock isolation, C^0 coastal swash wetness/albedo continuity
// across depth = 0 (warm 290 K run-up and frozen 265 K suppression), and radial margin elevation parity.
[[nodiscard]] inline bool checkShorelineSwashOverlayContracts() {
    using namespace surfaceExplorer;

    // 1. applyWaterFlowOverlaySurfaceOpticalProperties: C^0 continuity across depth = 0 on warm liquid water,
    // partial-coverage preservation, 265 K freeze suppression, and smooth sea-ice wetness attenuation.
    SurfaceOpticalProperties swashProperties{
        .roughness = 0.86f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 0.25f,
        .snowIceCover = 0.15f,
        .mineralGrainScale = 0.20f,
    };
    applyCoastalSwashSurfaceOpticalProperties(swashProperties, 0.85);
    const SurfaceOpticalProperties warmFullHairline =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 1.0e-7, 0.0f, 288.0f);
    const SurfaceOpticalProperties warmPartialHairline =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 0.5f, 1.0e-7, 0.0f, 288.0f);
    const SurfaceOpticalProperties warmPartialDeep =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 0.5f, 0.12, 0.0f, 288.0f);
    const SurfaceOpticalProperties dryRockProperties{.roughness = 0.88f, .wetness = 0.0f};
    const SurfaceOpticalProperties coldHairlineOptics =
        applyWaterFlowOverlaySurfaceOpticalProperties(dryRockProperties, 1.0f, 1.0e-7, 0.0f, 265.0f);
    const SurfaceOpticalProperties coldShallowOptics =
        applyWaterFlowOverlaySurfaceOpticalProperties(dryRockProperties, 1.0f, 0.04, 0.0f, 265.0f);
    const SurfaceOpticalProperties partialSeaIce =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 0.50, 0.50f, 265.0f);
    const SurfaceOpticalProperties fullSeaIce =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 0.50, 1.0f, 265.0f);
    if (std::abs(warmFullHairline.wetness - 1.0f) > 1.0e-5f || warmFullHairline.snowIceCover != 0.0f ||
        std::abs(warmPartialHairline.wetness - swashProperties.wetness) > 1.0e-5f ||
        std::abs(warmPartialHairline.roughness - swashProperties.roughness) > 1.0e-5f ||
        std::abs(warmPartialDeep.wetness - 1.0f) > 1.0e-5f || coldHairlineOptics.wetness != 0.0f ||
        std::abs(coldShallowOptics.wetness - 0.50f) > 1.0e-5f || std::abs(partialSeaIce.wetness - 0.50f) > 1.0e-5f ||
        fullSeaIce.wetness != 0.0f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: optical wetness continuity failed "
                     "(warmFull=%.4f warmPartial=%.4f coldHairline=%.4f coldShallow=%.4f halfIce=%.4f fullIce=%.4f)\n",
                     warmFullHairline.wetness, warmPartialHairline.wetness, coldHairlineOptics.wetness,
                     coldShallowOptics.wetness, partialSeaIce.wetness, fullSeaIce.wetness);
        return false;
    }

    const glm::vec3 drySandAlbedoRgb{0.46f, 0.40f, 0.31f};
    const glm::vec3 wetWaterAlbedoRgb{0.02f, 0.06f, 0.12f};
    const auto makeWaterFlowPatch = [&](double wetSurfaceElevationMeters, float wetMobileDepthMeters,
                                        float waterTemperatureKelvin = 288.0f, double edgeBlendMarginMeters = 0.0) {
        auto patch = std::make_shared<LocalSurfaceFlowSnapshot>();
        patch->fluidKind = SurfaceFlowFluidKind::Water;
        patch->centerDirectionUnit = glm::dvec3{0.0, 1.0, 0.0};
        patch->eastAxisUnit = glm::dvec3{1.0, 0.0, 0.0};
        patch->southAxisUnit = glm::dvec3{0.0, 0.0, 1.0};
        patch->planetRadiusMeters = 6'371'000.0;
        patch->minimumNormalDot = 0.0;
        patch->gridSideCells = 2U;
        patch->cellSpacingMeters = 2.0;
        patch->halfExtentMeters = 2.0;
        patch->edgeBlendMarginMeters = edgeBlendMarginMeters;
        patch->hasActiveMobileFlow = true;
        patch->surfaceElevationMeters = {wetSurfaceElevationMeters, 0.80, wetSurfaceElevationMeters, 0.80};
        patch->mobileDepthMeters = {wetMobileDepthMeters, 0.0f, wetMobileDepthMeters, 0.0f};
        patch->temperatureKelvin = {waterTemperatureKelvin, std::min(waterTemperatureKelvin, 290.0f),
                                    waterTemperatureKelvin, std::min(waterTemperatureKelvin, 290.0f)};
        patch->matteAlbedoRgb = {wetWaterAlbedoRgb, drySandAlbedoRgb, wetWaterAlbedoRgb, drySandAlbedoRgb};
        patch->initialWaterMask = {1U, 0U, 1U, 0U};
        return patch;
    };
    const auto makeDrySample = [&](double bedElevationMeters, glm::vec3 albedoRgb, SurfaceOpticalProperties optics,
                                   bool hasNearbyWaterSurface, double referenceWaterElevationMeters,
                                   float surfaceTemperatureKelvin = 290.0f) {
        return SurfaceMaterialSample{
            .column = makeSurfaceVoxelColumn(bedElevationMeters),
            .surfaceTemperatureKelvin = surfaceTemperatureKelvin,
            .matteAlbedoRgb = albedoRgb,
            .oceanSurfaceDecomposition =
                OceanAndSeaIceSurfaceDecomposition{
                    .solidBedElevationMeters = bedElevationMeters,
                    .waterSurfaceReferenceElevationMeters = referenceWaterElevationMeters,
                    .dryBedAlbedoRgb = drySandAlbedoRgb,
                    .hasWater = false,
                    .hasNearbyWaterSurface = hasNearbyWaterSurface,
                },
            .opticalProperties = optics,
        };
    };
    const glm::dvec3 patchCenterDirection{0.0, 1.0, 0.0};

    // 2. Protruding 2.0 m SWE wet cell onto statically dry 0.25 m beach sand (+0.10 m bed > 0.0 m water):
    // must keep hasWater == false, preserve single Lekner-Dorf dryBedAlbedoRgb, and keep swash sheen untouched.
    glm::vec3 preWettedBeachAlbedoRgb = drySandAlbedoRgb;
    SurfaceOpticalProperties preWettedBeachOptics{.roughness = 0.86f, .wetness = 0.0f};
    applyCoastalSwashWetRockAlbedo(preWettedBeachAlbedoRgb, 0.10, 1.5, 1.0, &preWettedBeachOptics);
    SurfaceRelief protrudingRelief{};
    protrudingRelief.localFlow = makeWaterFlowPatch(0.0, 0.40f);
    double protrudingElevationMeters = 0.10;
    SurfaceMaterialSample protrudingSample =
        makeDrySample(protrudingElevationMeters, preWettedBeachAlbedoRgb, preWettedBeachOptics, true, 0.0);
    compositeSurfaceReliefOverlays(protrudingRelief, patchCenterDirection, false, false, protrudingSample,
                                   protrudingElevationMeters);
    if (protrudingSample.oceanSurfaceDecomposition.hasWater ||
        protrudingSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters != 0.0 ||
        std::abs(protrudingElevationMeters - 0.10) > 1.0e-9 ||
        glm::length(protrudingSample.matteAlbedoRgb - preWettedBeachAlbedoRgb) > 1.0e-6f ||
        std::abs(protrudingSample.opticalProperties.wetness - preWettedBeachOptics.wetness) > 1.0e-5f ||
        glm::length(protrudingSample.oceanSurfaceDecomposition.dryBedAlbedoRgb - drySandAlbedoRgb) > 1.0e-6f) {
        std::fprintf(stderr, "[FAIL] ShorelineSwashOverlayTests: protruding SWE wet cell corrupted dry beach.\n");
        return false;
    }

    // 3. Dry upland rock (!hasWater && !hasNearbyWaterSurface && isDryCoastalWaterCell): wetness stays 0.0f and dry
    // albedo stays untouched across both compositeSurfaceReliefOverlays and direct helper evaluation.
    const glm::dvec3 dryUplandDirection = glm::normalize(glm::dvec3{0.40 / 6'371'000.0, 1.0, 0.0});
    double dryUplandElevationMeters = 5.0;
    SurfaceMaterialSample dryUplandSample =
        makeDrySample(dryUplandElevationMeters, drySandAlbedoRgb, dryRockProperties, false, 0.0);
    compositeSurfaceReliefOverlays(protrudingRelief, dryUplandDirection, false, false, dryUplandSample,
                                   dryUplandElevationMeters);
    const float directDryUplandWetness = evaluateDryAboveWaterlineCapillarySwashWetness(
        dryUplandSample.oceanSurfaceDecomposition, dryUplandElevationMeters, dryUplandElevationMeters, true, 290.0f,
        1.0);
    if (dryUplandSample.oceanSurfaceDecomposition.hasWater ||
        dryUplandSample.oceanSurfaceDecomposition.hasNearbyWaterSurface ||
        dryUplandSample.opticalProperties.wetness != 0.0f || directDryUplandWetness != 0.0f ||
        glm::length(dryUplandSample.matteAlbedoRgb - drySandAlbedoRgb) > 1.0e-6f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: dry upland rock got spuriously wetted "
                     "(wetness=%.4f directWet=%.4f albedoDiff=%.6f)\n",
                     dryUplandSample.opticalProperties.wetness, directDryUplandWetness,
                     glm::length(dryUplandSample.matteAlbedoRgb - drySandAlbedoRgb));
        return false;
    }

    // 4. Warm (290 K) shallow wave run-up surge sweeping bed across pureLiquidWaterElevationMeters = 0.12 m:
    // strictly C^0 continuous wetness and Pass-1 seabed/dry-beach albedo across submerged, hairline (5e-5 m), and dry.
    SurfaceRelief warmSurgeRelief{};
    warmSurgeRelief.localFlow = makeWaterFlowPatch(0.12, 0.40f, 290.0f);
    const auto sampleReliefAtBed = [&](const SurfaceRelief& relief, double bedElevationMeters,
                                       float temperatureKelvin) {
        double elevationMeters = bedElevationMeters;
        SurfaceMaterialSample sample =
            makeDrySample(bedElevationMeters, drySandAlbedoRgb, dryRockProperties, true, 0.0, temperatureKelvin);
        compositeSurfaceReliefOverlays(relief, patchCenterDirection, false, false, sample, elevationMeters);
        return sample;
    };
    const SurfaceMaterialSample warmSubmerged = sampleReliefAtBed(warmSurgeRelief, 0.119, 290.0f);
    const SurfaceMaterialSample warmHairline = sampleReliefAtBed(warmSurgeRelief, 0.11995, 290.0f);
    const SurfaceMaterialSample warmDry = sampleReliefAtBed(warmSurgeRelief, 0.121, 290.0f);
    const glm::vec3 warmSubmergedSeabedAlbedo = evaluateLeknerDorfWetRockAlbedoRgb(
        warmSubmerged.oceanSurfaceDecomposition.dryBedAlbedoRgb,
        static_cast<double>(warmSubmerged.oceanSurfaceDecomposition.seabedWetnessFraction));
    if (!warmSubmerged.oceanSurfaceDecomposition.hasWater || warmHairline.oceanSurfaceDecomposition.hasWater ||
        warmDry.oceanSurfaceDecomposition.hasWater ||
        std::abs(warmSubmerged.opticalProperties.wetness - warmDry.opticalProperties.wetness) >= 0.02f ||
        std::abs(warmSubmerged.oceanSurfaceDecomposition.seabedWetnessFraction - 1.0f) > 1.0e-5f ||
        std::abs(warmHairline.opticalProperties.wetness - 1.0f) > 1.0e-5f ||
        glm::length(warmSubmergedSeabedAlbedo - warmHairline.matteAlbedoRgb) > 1.0e-4f ||
        glm::length(warmSubmergedSeabedAlbedo - warmDry.matteAlbedoRgb) > 0.01f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: warm run-up C^0 continuity failed "
                     "(subWet=%.4f hairWet=%.4f dryWet=%.4f seabedWet=%.4f albSubHair=%.5f albSubDry=%.5f)\n",
                     warmSubmerged.opticalProperties.wetness, warmHairline.opticalProperties.wetness,
                     warmDry.opticalProperties.wetness, warmSubmerged.oceanSurfaceDecomposition.seabedWetnessFraction,
                     glm::length(warmSubmergedSeabedAlbedo - warmHairline.matteAlbedoRgb),
                     glm::length(warmSubmergedSeabedAlbedo - warmDry.matteAlbedoRgb));
        return false;
    }

    // 5. Cold (265 K) frozen-water surge across 0.12 m: suppresses capillary swash above/at hairline while ramping
    // submerged seabed wetness smoothly with depth (0.0 -> 0.0125 -> 0.25) with zero jump across depth = 0.
    SurfaceRelief coldSurgeRelief{};
    coldSurgeRelief.localFlow = makeWaterFlowPatch(0.12, 0.40f, 265.0f);
    const SurfaceMaterialSample coldSubmergedThin = sampleReliefAtBed(coldSurgeRelief, 0.119, 265.0f);
    const SurfaceMaterialSample coldSubmergedTwoCentimeters = sampleReliefAtBed(coldSurgeRelief, 0.10, 265.0f);
    const SurfaceMaterialSample coldHairlineSample = sampleReliefAtBed(coldSurgeRelief, 0.11995, 265.0f);
    const SurfaceMaterialSample coldDrySample = sampleReliefAtBed(coldSurgeRelief, 0.121, 265.0f);
    if (coldDrySample.opticalProperties.wetness != 0.0f || coldHairlineSample.opticalProperties.wetness != 0.0f ||
        glm::length(coldDrySample.matteAlbedoRgb - drySandAlbedoRgb) > 1.0e-6f ||
        glm::length(coldHairlineSample.matteAlbedoRgb - drySandAlbedoRgb) > 1.0e-6f ||
        std::abs(coldSubmergedThin.opticalProperties.wetness - 0.0125f) > 1.0e-4f ||
        std::abs(coldSubmergedThin.oceanSurfaceDecomposition.seabedWetnessFraction - 0.0125f) > 1.0e-4f ||
        std::abs(coldSubmergedThin.opticalProperties.wetness - coldDrySample.opticalProperties.wetness) >= 0.02f ||
        std::abs(coldSubmergedTwoCentimeters.oceanSurfaceDecomposition.seabedWetnessFraction - 0.25f) > 1.0e-4f ||
        std::abs(coldSubmergedTwoCentimeters.opticalProperties.wetness - 0.25f) > 1.0e-4f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: cold 265 K freeze suppression failed "
                     "(dryWet=%.4f hairWet=%.4f thinWet=%.4f twoCmWet=%.4f)\n",
                     coldDrySample.opticalProperties.wetness, coldHairlineSample.opticalProperties.wetness,
                     coldSubmergedThin.opticalProperties.wetness,
                     coldSubmergedTwoCentimeters.opticalProperties.wetness);
        return false;
    }

    // 6. Outer radial edgeBlendMarginMeters ring parity on dry coastal cell (!hasWater && hasNearbyWaterSurface):
    // must blend liquid surface from waterSurfaceReferenceElevationMeters (0.0 m), never from dry bed (+0.80 m).
    const auto marginPatch = makeWaterFlowPatch(0.20, 0.50f, 288.0f, 1.5);
    const glm::dvec3 radialMarginDirection = glm::normalize(glm::dvec3{-1.25 / 6'371'000.0, 1.0, 0.0});
    OceanAndSeaIceSurfaceDecomposition dryCoastalOcean{
        .solidBedElevationMeters = 0.80,
        .waterSurfaceReferenceElevationMeters = 0.0,
        .dryBedAlbedoRgb = drySandAlbedoRgb,
        .hasWater = false,
        .hasNearbyWaterSurface = true,
    };
    double radialElevationMeters = 0.80;
    float radialTemperatureKelvin = 290.0f;
    glm::vec3 radialAlbedoRgb = drySandAlbedoRgb;
    double radialBlendWeight = 0.0;
    const bool appliedMargin = sampleLocalSurfaceFlowOverlayWithSeaIce(
        *marginPatch, dryCoastalOcean, radialMarginDirection, 0.80, 290.0f, drySandAlbedoRgb, radialElevationMeters,
        radialTemperatureKelvin, radialAlbedoRgb, 0.25, false, &radialBlendWeight);
    const double expectedRadialElevationMeters = radialBlendWeight * 0.20;
    if (!appliedMargin || !(radialBlendWeight > 0.05 && radialBlendWeight < 0.95) ||
        std::abs(radialElevationMeters - expectedRadialElevationMeters) > 1.0e-6) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: radial margin base-elevation parity failed "
                     "(applied=%d blend=%.4f elev=%.6f expected=%.6f)\n",
                     appliedMargin ? 1 : 0, radialBlendWeight, radialElevationMeters, expectedRadialElevationMeters);
        return false;
    }

    return true;
}

} // namespace derivean::engine::test
