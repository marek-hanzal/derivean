#include "surface-detail-textures/fn/GenerateLooseSurficialDetailLayers.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {
namespace {

struct AngularClastEvaluation {
    float elevation = 0.0f;
    float edgeLipWear = 0.0f;
    float mineralTone = 0.5f;
    float cleavageGrain = 0.0f;
};

[[nodiscard]] AngularClastEvaluation evaluateAngularClast(const PeriodicDetailVoronoiSample& sample,
                                                          float minimumVariantThreshold, float baseElevation,
                                                          float reliefAmplitude, float bevelWidth) noexcept {
    AngularClastEvaluation result{};
    if (sample.variantScalar < minimumVariantThreshold) {
        return result;
    }
    const float shoulder = smoothstepRange(0.022f, bevelWidth, sample.edgeDistance);
    const float planarFacet =
        sample.offsetFromFeatureX * sample.facetTiltX + sample.offsetFromFeatureY * sample.facetTiltY;
    const float polyhedralProfile = std::clamp(0.64f + planarFacet * 0.44f - sample.nearestDistance * 0.26f +
                                                   (sample.facetElevation - 0.5f) * 0.30f,
                                               0.18f, 1.0f);
    result.elevation = shoulder * (baseElevation + reliefAmplitude * polyhedralProfile);
    result.edgeLipWear = smoothstepRange(0.035f, bevelWidth * 0.72f, sample.edgeDistance) *
                         (1.0f - smoothstepRange(bevelWidth * 0.72f, bevelWidth * 1.45f, sample.edgeDistance));
    result.mineralTone = sample.mineralTone;
    result.cleavageGrain = planarFacet;
    return result;
}

} // namespace

SurfaceDetailHeightField generateTalusScreeClastsDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(13.5f, 20.0f, 11.0f);

    const PeriodicGradientLattice2d warpX = buildPeriodicGradientLattice2d(10, 10, 41113U);
    const PeriodicGradientLattice2d warpY = buildPeriodicGradientLattice2d(10, 10, 42131U);
    const PeriodicGradientLattice2d rockSurfaceLow = buildPeriodicGradientLattice2d(24, 24, 43133U);
    const PeriodicGradientLattice2d rockSurfaceHigh = buildPeriodicGradientLattice2d(64, 64, 44149U);
    const PeriodicGradientLattice2d gritMicro = buildPeriodicGradientLattice2d(128, 128, 45161U);

    // Three coprime nested Voronoi scales: coarse ~25 cm blocks, medium ~9 cm cobbles, fine ~3 cm scree gravel.
    const PeriodicVoronoiLattice2d coarseClasts = buildPeriodicVoronoiLattice2d(6, 6, 0.86f, 46171U);
    const PeriodicVoronoiLattice2d mediumClasts = buildPeriodicVoronoiLattice2d(13, 13, 0.90f, 47189U);
    const PeriodicVoronoiLattice2d fineGravel = buildPeriodicVoronoiLattice2d(31, 31, 0.92f, 48193U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float chipWarpX = samplePeriodicGradientNoise2d(warpX, normalizedX, normalizedY) * 0.014f;
        const float chipWarpY = samplePeriodicGradientNoise2d(warpY, normalizedX, normalizedY) * 0.014f;

        const PeriodicDetailVoronoiSample coarseSample =
            samplePeriodicVoronoi2d(coarseClasts, normalizedX + chipWarpX + 0.37f, normalizedY + chipWarpY + 0.61f);
        const PeriodicDetailVoronoiSample mediumSample = samplePeriodicVoronoi2d(
            mediumClasts, normalizedX + chipWarpX * 0.7f + 0.73f, normalizedY + chipWarpY * 0.7f + 0.19f);
        const PeriodicDetailVoronoiSample fineSample =
            samplePeriodicVoronoi2d(fineGravel, normalizedX + 0.13f, normalizedY + 0.83f);

        const AngularClastEvaluation coarse = evaluateAngularClast(coarseSample, 0.22f, 0.42f, 0.58f, 0.20f);
        const AngularClastEvaluation medium = evaluateAngularClast(mediumSample, 0.0f, 0.22f, 0.46f, 0.17f);
        const AngularClastEvaluation fine = evaluateAngularClast(fineSample, 0.0f, 0.05f, 0.30f, 0.14f);

        AngularClastEvaluation winner = fine;
        float scaleRoughnessBias = 0.10f;
        if (medium.elevation >= winner.elevation) {
            winner = medium;
            scaleRoughnessBias = 0.02f;
        }
        if (coarse.elevation >= winner.elevation) {
            winner = coarse;
            scaleRoughnessBias = -0.05f;
        }

        const float surfaceGrain = samplePeriodicGradientNoise2d(rockSurfaceLow, normalizedX, normalizedY) * 0.60f +
                                   samplePeriodicGradientNoise2d(rockSurfaceHigh, normalizedX, normalizedY) * 0.40f;
        const float fineGrit = samplePeriodicGradientNoise2d(gritMicro, normalizedX, normalizedY);

        const float interClastPocket = 1.0f - smoothstepRange(0.06f, 0.34f, winner.elevation);
        const float heightSample =
            std::max(0.0f, winner.elevation + (surfaceGrain * 0.032f + fineGrit * 0.014f) * (1.0f - interClastPocket));

        const float albedoSample = 0.52f + (winner.mineralTone - 0.5f) * 0.36f + winner.edgeLipWear * 0.12f +
                                   surfaceGrain * 0.05f - interClastPocket * 0.30f;
        const float roughnessSample =
            0.50f + scaleRoughnessBias + fineGrit * 0.09f - winner.edgeLipWear * 0.08f + interClastPocket * 0.22f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.06f, 0.94f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.12f, 0.92f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(winner.edgeLipWear * (1.0f - interClastPocket) * 0.85f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] = std::clamp(1.0f - interClastPocket * 0.72f, 0.18f, 1.0f);
    });
    return field;
}

SurfaceDetailHeightField generateSoilLoamTurfDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(10.5f, 14.5f, 8.5f, true);

    const PeriodicGradientLattice2d turfPatchLow = buildPeriodicGradientLattice2d(6, 6, 51109U);
    const PeriodicGradientLattice2d turfPatchMiddle = buildPeriodicGradientLattice2d(12, 12, 52121U);
    const PeriodicGradientLattice2d turfPatchHigh = buildPeriodicGradientLattice2d(24, 24, 53129U);
    const PeriodicGradientLattice2d fiberStrandPrimary = buildPeriodicGradientLattice2d(48, 14, 54139U);
    const PeriodicGradientLattice2d fiberStrandCross = buildPeriodicGradientLattice2d(16, 52, 55147U);
    const PeriodicGradientLattice2d fiberWarp = buildPeriodicGradientLattice2d(14, 14, 56167U);
    const PeriodicGradientLattice2d humusMicroGrain = buildPeriodicGradientLattice2d(96, 96, 57173U);

    const PeriodicVoronoiLattice2d soilClods = buildPeriodicVoronoiLattice2d(13, 13, 0.90f, 58189U);
    const PeriodicVoronoiLattice2d soilCrumbs = buildPeriodicVoronoiLattice2d(29, 29, 0.92f, 59197U);
    const PeriodicVoronoiLattice2d embeddedPebbles = buildPeriodicVoronoiLattice2d(23, 23, 0.86f, 60209U);
    const PeriodicVoronoiLattice2d grassTussocks = buildPeriodicVoronoiLattice2d(11, 11, 0.84f, 61211U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        // Organic root-bound humus clods and damp dark soil crevices strictly stratified in [0.0 .. 0.38].
        const PeriodicDetailVoronoiSample clod =
            samplePeriodicVoronoi2d(soilClods, normalizedX + 0.23f, normalizedY + 0.59f);
        const PeriodicDetailVoronoiSample crumb =
            samplePeriodicVoronoi2d(soilCrumbs, normalizedX + 0.67f, normalizedY + 0.31f);
        const float microHumus = samplePeriodicGradientNoise2d(humusMicroGrain, normalizedX, normalizedY);
        const float clodDome = smoothstepRange(0.02f, 0.22f, clod.edgeDistance) * (0.58f + 0.42f * clod.facetElevation);
        const float crumbTexture =
            smoothstepRange(0.02f, 0.18f, crumb.edgeDistance) * (0.50f + 0.50f * crumb.facetElevation);
        const float soilCrevice = 1.0f - smoothstepRange(0.02f, 0.13f, clod.edgeDistance);
        const float soilElevation = std::clamp(
            0.03f + clodDome * 0.21f + crumbTexture * 0.11f + microHumus * 0.028f - soilCrevice * 0.04f, 0.01f, 0.38f);

        // Scattered tiny embedded mineral pebbles protruding cleanly from the humus.
        const PeriodicDetailVoronoiSample pebble =
            samplePeriodicVoronoi2d(embeddedPebbles, normalizedX + 0.47f, normalizedY + 0.17f);
        const float pebblePresence = smoothstepRange(0.72f, 0.84f, pebble.variantScalar);
        const float pebbleDome = pebblePresence * (1.0f - smoothstepRange(0.10f, 0.30f, pebble.nearestDistance));
        const float pebbleElevation =
            pebbleDome > 0.02f ? (0.24f + pebbleDome * (0.22f + pebble.facetElevation * 0.10f)) : 0.0f;

        // Clumped fibrous tufted grass and moss micro-relief occupying [0.45 .. 0.99].
        const float patchMacro =
            samplePeriodicFractalNoise2d(normalizedX, normalizedY, turfPatchLow, turfPatchMiddle, turfPatchHigh);
        const PeriodicDetailVoronoiSample tussock =
            samplePeriodicVoronoi2d(grassTussocks, normalizedX + 0.81f, normalizedY + 0.43f);
        const float tussockClump =
            smoothstepRange(0.18f, 0.76f, 0.52f + patchMacro * 0.46f - tussock.nearestDistance * 0.42f);

        const float swirl = samplePeriodicGradientNoise2d(fiberWarp, normalizedX, normalizedY) * 0.028f;
        const float strandPrimary =
            1.0f -
            std::abs(samplePeriodicGradientNoise2d(fiberStrandPrimary, normalizedX + swirl, normalizedY - swirl));
        const float strandCross =
            1.0f - std::abs(samplePeriodicGradientNoise2d(fiberStrandCross, normalizedX - swirl, normalizedY + swirl));
        const float fibrousBlades = std::max(strandPrimary * strandPrimary, strandCross * strandCross);
        const float tuftElevation =
            tussockClump > 0.18f ? (0.45f + tussockClump * (0.24f + fibrousBlades * 0.30f)) : 0.0f;

        float finalElevation = soilElevation;
        float albedoSample = 0.36f + (clod.mineralTone - 0.5f) * 0.14f + microHumus * 0.06f - soilCrevice * 0.16f;
        float roughnessSample = 0.48f - soilCrevice * 0.10f + microHumus * 0.08f;
        float edgeHighlight = 0.0f;
        float creviceOcclusion = 1.0f - soilCrevice * 0.56f;

        if (pebbleElevation > finalElevation) {
            finalElevation = pebbleElevation;
            albedoSample = 0.66f + (pebble.mineralTone - 0.5f) * 0.22f;
            roughnessSample = 0.40f + microHumus * 0.06f;
            edgeHighlight = smoothstepRange(0.25f, 0.80f, pebbleDome) * 0.45f;
            creviceOcclusion = 0.92f;
        }
        if (tuftElevation > finalElevation) {
            finalElevation = tuftElevation;
            albedoSample = 0.52f + (tussock.mineralTone - 0.5f) * 0.18f + fibrousBlades * 0.16f + microHumus * 0.04f;
            roughnessSample = 0.62f + (1.0f - fibrousBlades) * 0.14f;
            edgeHighlight = smoothstepRange(0.55f, 0.92f, fibrousBlades) * tussockClump * 0.55f;
            creviceOcclusion = 0.56f + fibrousBlades * 0.44f;
        }

        field.heightValues[texelIndex] = std::clamp(finalElevation, 0.0f, 1.0f);
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.08f, 0.92f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.15f, 0.92f);
        field.extraEdgeWearValues[texelIndex] = std::clamp(edgeHighlight, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] = std::clamp(creviceOcclusion, 0.26f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
