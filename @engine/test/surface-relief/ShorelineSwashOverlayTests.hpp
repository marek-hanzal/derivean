#pragma once

#include "surface-relief/fn/BuildPlanetarySurfaceRelief.hpp"
#include "surface-relief/fn/CompositeSurfaceReliefOverlays.hpp"
#include "surface-relief/fn/EvaluateOceanAndSeaIceSurface.hpp"
#include "surface-relief/fn/SurfaceOpticalPropertiesHelpers.hpp"

#include <cmath>
#include <cstdio>
#include <glm/geometric.hpp>
#include <memory>

namespace derivean::engine::test {

// Verifies Fix 2 shoreline SWE submergence clamping, single Lekner-Dorf dry-bed preservation, and C^0 coastal swash
// wetness continuity across depth = 0 on both protruding 2.0 m SWE cells and genuine wave run-up surges.
[[nodiscard]] inline bool checkShorelineSwashOverlayContracts() {
    using namespace surfaceExplorer;

    // 1. applyWaterFlowOverlaySurfaceOpticalProperties must keep coastal swash wetness C^0 continuous across depth = 0
    // for open liquid water, while attenuating wetness proportionally on sea ice.
    SurfaceOpticalProperties swashProperties{
        .roughness = 0.86f,
        .wetness = 0.0f,
        .exposedBedrockStrata = 0.25f,
        .snowIceCover = 0.15f,
        .mineralGrainScale = 0.20f,
    };
    applyCoastalSwashSurfaceOpticalProperties(swashProperties, 0.85);
    const SurfaceOpticalProperties hairlineLiquidProperties =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 1.0e-7, 0.0f, 288.0f);
    const SurfaceOpticalProperties shallowLiquidProperties =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 0.04, 0.0f, 288.0f);
    const SurfaceOpticalProperties deepLiquidProperties =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 0.12, 0.0f, 288.0f);
    const SurfaceOpticalProperties partialSeaIceProperties =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 0.50, 0.50f, 265.0f);
    const SurfaceOpticalProperties fullSeaIceProperties =
        applyWaterFlowOverlaySurfaceOpticalProperties(swashProperties, 1.0f, 0.50, 1.0f, 265.0f);

    if (std::abs(hairlineLiquidProperties.wetness - swashProperties.wetness) > 1.0e-5f ||
        std::abs(shallowLiquidProperties.wetness - swashProperties.wetness) > 1.0e-5f ||
        std::abs(deepLiquidProperties.wetness - 1.0f) > 1.0e-5f || hairlineLiquidProperties.snowIceCover != 0.0f ||
        std::abs(partialSeaIceProperties.wetness - 0.50f * swashProperties.wetness) > 1.0e-5f ||
        fullSeaIceProperties.wetness != 0.0f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: optical wetness continuity failed "
                     "(base=%.4f hairline=%.4f shallow=%.4f deep=%.4f halfIce=%.4f fullIce=%.4f)\n",
                     swashProperties.wetness, hairlineLiquidProperties.wetness, shallowLiquidProperties.wetness,
                     deepLiquidProperties.wetness, partialSeaIceProperties.wetness, fullSeaIceProperties.wetness);
        return false;
    }

    // Build a 2x2 Water local flow patch (2.0 m spacing) where west corners are wet and east corners are dry so the
    // patch midpoint (weightEast = 0.50, weightSouth = 0.50) has wetFraction = 0.50 > 0.42 (blended mobile depth > 0).
    const glm::vec3 drySandAlbedoRgb{0.46f, 0.40f, 0.31f};
    const glm::vec3 wetWaterAlbedoRgb{0.02f, 0.06f, 0.12f};
    const auto makeWaterFlowPatch = [&](double wetSurfaceElevationMeters, float wetMobileDepthMeters) {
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
        patch->edgeBlendMarginMeters = 0.0;
        patch->hasActiveMobileFlow = true;
        patch->surfaceElevationMeters = {wetSurfaceElevationMeters, 0.80, wetSurfaceElevationMeters, 0.80};
        patch->mobileDepthMeters = {wetMobileDepthMeters, 0.0f, wetMobileDepthMeters, 0.0f};
        patch->temperatureKelvin = {288.0f, 290.0f, 288.0f, 290.0f};
        patch->matteAlbedoRgb = {wetWaterAlbedoRgb, drySandAlbedoRgb, wetWaterAlbedoRgb, drySandAlbedoRgb};
        patch->initialWaterMask = {1U, 0U, 1U, 0U};
        return patch;
    };

    const glm::dvec3 patchCenterDirection{0.0, 1.0, 0.0};

    // 2. Protruding 2.0 m SWE wet cell falling onto statically dry 0.25 m beach sand (+0.10 m bed > 0.0 m water):
    // must NOT mark hasWater = true, must NOT double-darken dryBedAlbedoRgb, and must preserve swash wetness sheen.
    glm::vec3 preWettedBeachAlbedoRgb = drySandAlbedoRgb;
    SurfaceOpticalProperties preWettedBeachOptics{.roughness = 0.86f, .wetness = 0.0f};
    applyCoastalSwashWetRockAlbedo(preWettedBeachAlbedoRgb, 0.10, 1.5, 1.0, &preWettedBeachOptics);

    SurfaceRelief protrudingRelief{};
    protrudingRelief.localFlow = makeWaterFlowPatch(0.0, 0.40f);
    double protrudingElevationMeters = 0.10;
    SurfaceMaterialSample protrudingSample{
        .column = makeSurfaceVoxelColumn(protrudingElevationMeters),
        .surfaceTemperatureKelvin = 290.0f,
        .matteAlbedoRgb = preWettedBeachAlbedoRgb,
        .oceanSurfaceDecomposition =
            OceanAndSeaIceSurfaceDecomposition{
                .solidBedElevationMeters = protrudingElevationMeters,
                .waterSurfaceReferenceElevationMeters = 0.0,
                .dryBedAlbedoRgb = drySandAlbedoRgb,
                .hasWater = false,
                .hasNearbyWaterSurface = true,
            },
        .opticalProperties = preWettedBeachOptics,
    };
    compositeSurfaceReliefOverlays(protrudingRelief, patchCenterDirection, false, false, protrudingSample,
                                   protrudingElevationMeters);
    if (protrudingSample.oceanSurfaceDecomposition.hasWater ||
        protrudingSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters != 0.0 ||
        std::abs(protrudingElevationMeters - 0.10) > 1.0e-9 ||
        glm::length(protrudingSample.matteAlbedoRgb - preWettedBeachAlbedoRgb) > 1.0e-6f ||
        std::abs(protrudingSample.opticalProperties.wetness - preWettedBeachOptics.wetness) > 1.0e-5f ||
        glm::length(protrudingSample.oceanSurfaceDecomposition.dryBedAlbedoRgb - drySandAlbedoRgb) > 1.0e-6f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: protruding SWE wet cell corrupted dry 0.25 m beach "
                     "(hasWater=%d depth=%.5f elev=%.5f albedoDiff=%.6f wetness=%.4f expectedWetness=%.4f)\n",
                     protrudingSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     protrudingSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters, protrudingElevationMeters,
                     glm::length(protrudingSample.matteAlbedoRgb - preWettedBeachAlbedoRgb),
                     protrudingSample.opticalProperties.wetness, preWettedBeachOptics.wetness);
        return false;
    }

    // 3. Genuine wave run-up rising ABOVE solidBedElevationMeters (+0.18 m water over +0.10 m beach sand, and +0.12 m
    // shallow surge over +0.10 m bone-dry upland sand): must submerge smoothly with exact geometric depth clamp,
    // un-wetted dryBedAlbedoRgb (single Lekner-Dorf darkening only), and smooth seabed wetness ramp.
    SurfaceRelief runupRelief{};
    runupRelief.localFlow = makeWaterFlowPatch(0.18, 0.60f);
    double runupElevationMeters = 0.10;
    SurfaceMaterialSample runupSample{
        .column = makeSurfaceVoxelColumn(runupElevationMeters),
        .surfaceTemperatureKelvin = 290.0f,
        .matteAlbedoRgb = preWettedBeachAlbedoRgb,
        .oceanSurfaceDecomposition =
            OceanAndSeaIceSurfaceDecomposition{
                .solidBedElevationMeters = runupElevationMeters,
                .waterSurfaceReferenceElevationMeters = 0.0,
                .dryBedAlbedoRgb = drySandAlbedoRgb,
                .hasWater = false,
                .hasNearbyWaterSurface = true,
            },
        .opticalProperties = preWettedBeachOptics,
    };
    compositeSurfaceReliefOverlays(runupRelief, patchCenterDirection, false, false, runupSample, runupElevationMeters);
    if (!runupSample.oceanSurfaceDecomposition.hasWater ||
        std::abs(runupSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters - 0.08) > 1.0e-6 ||
        std::abs(runupElevationMeters - 0.18) > 1.0e-6 ||
        glm::length(runupSample.oceanSurfaceDecomposition.dryBedAlbedoRgb - drySandAlbedoRgb) > 1.0e-6f ||
        runupSample.opticalProperties.wetness < preWettedBeachOptics.wetness - 1.0e-5f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: wave run-up above dry beach failed "
                     "(hasWater=%d depth=%.5f elev=%.5f dryBedDiff=%.6f wetness=%.4f)\n",
                     runupSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     runupSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters, runupElevationMeters,
                     glm::length(runupSample.oceanSurfaceDecomposition.dryBedAlbedoRgb - drySandAlbedoRgb),
                     runupSample.opticalProperties.wetness);
        return false;
    }

    SurfaceRelief shallowSurgeRelief{};
    shallowSurgeRelief.localFlow = makeWaterFlowPatch(0.12, 0.40f);
    double shallowSurgeElevationMeters = 0.10;
    SurfaceMaterialSample shallowSurgeSample{
        .column = makeSurfaceVoxelColumn(shallowSurgeElevationMeters),
        .surfaceTemperatureKelvin = 290.0f,
        .matteAlbedoRgb = drySandAlbedoRgb,
        .oceanSurfaceDecomposition =
            OceanAndSeaIceSurfaceDecomposition{
                .solidBedElevationMeters = shallowSurgeElevationMeters,
                .waterSurfaceReferenceElevationMeters = 0.0,
                .dryBedAlbedoRgb = drySandAlbedoRgb,
                .hasWater = false,
                .hasNearbyWaterSurface = true,
            },
        .opticalProperties = SurfaceOpticalProperties{.roughness = 0.88f, .wetness = 0.0f},
    };
    compositeSurfaceReliefOverlays(shallowSurgeRelief, patchCenterDirection, false, false, shallowSurgeSample,
                                   shallowSurgeElevationMeters);
    if (!shallowSurgeSample.oceanSurfaceDecomposition.hasWater ||
        std::abs(shallowSurgeSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters - 0.02) > 1.0e-6 ||
        std::abs(shallowSurgeSample.oceanSurfaceDecomposition.seabedWetnessFraction - 0.25f) > 1.0e-5f ||
        std::abs(shallowSurgeSample.opticalProperties.wetness - 0.25f) > 1.0e-5f) {
        std::fprintf(stderr,
                     "[FAIL] ShorelineSwashOverlayTests: shallow surge wetness ramp failed "
                     "(hasWater=%d depth=%.5f seabedWet=%.4f opticalWet=%.4f)\n",
                     shallowSurgeSample.oceanSurfaceDecomposition.hasWater ? 1 : 0,
                     shallowSurgeSample.oceanSurfaceDecomposition.effectiveWaterDepthMeters,
                     shallowSurgeSample.oceanSurfaceDecomposition.seabedWetnessFraction,
                     shallowSurgeSample.opticalProperties.wetness);
        return false;
    }

    return true;
}

} // namespace derivean::engine::test
