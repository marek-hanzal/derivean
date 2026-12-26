#include "surface-detail-textures/fn/GenerateLooseSurficialDetailLayers.hpp"

#include "surface-detail-textures/constant/SurfaceDetailTextureConstants.hpp"
#include "surface-detail-textures/fn/SamplePeriodicDetailNoise.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>

namespace derivean::render::world {
namespace {

struct AngularShardEvaluation {
    float elevation = 0.0f;
    float edgeLipWear = 0.0f;
    float mineralTone = 0.5f;
    float roughnessBias = 0.0f;
};

[[nodiscard]] AngularShardEvaluation evaluateAngularRockShard(const PeriodicDetailVoronoiSample& sample,
                                                              float minimumVariantThreshold, float baseElevation,
                                                              float reliefAmplitude, float bevelWidth,
                                                              float roughnessBias) noexcept {
    AngularShardEvaluation result{};
    if (sample.variantScalar < minimumVariantThreshold) {
        return result;
    }
    const float shoulder = smoothstepRange(0.005f, bevelWidth, sample.edgeDistance);
    const float planarFacet =
        sample.offsetFromFeatureX * sample.facetTiltX + sample.offsetFromFeatureY * sample.facetTiltY;
    const float roundedPebbleDome = 1.0f - smoothstepRange(0.06f, 0.70f, sample.nearestDistance);
    const float angularProfile = std::clamp(
        0.40f + roundedPebbleDome * 0.28f + planarFacet * 0.44f + (sample.facetElevation - 0.5f) * 0.36f, 0.18f, 1.0f);
    result.elevation = shoulder * (baseElevation + reliefAmplitude * angularProfile);
    result.edgeLipWear = smoothstepRange(0.025f, bevelWidth * 0.72f, sample.edgeDistance) *
                         (1.0f - smoothstepRange(bevelWidth * 0.72f, bevelWidth * 1.55f, sample.edgeDistance));
    result.mineralTone = sample.mineralTone;
    result.roughnessBias = roughnessBias;
    return result;
}

} // namespace

SurfaceDetailHeightField generateTalusScreeClastsDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.2f, 10.8f, 7.5f);

    // Heavy multi-octave domain warp destroys honeycomb regularity so rock shards look fractured and scattered.
    const PeriodicGradientLattice2d coarseWarpX = buildPeriodicGradientLattice2d(4, 4, 41113U);
    const PeriodicGradientLattice2d coarseWarpY = buildPeriodicGradientLattice2d(4, 4, 42131U);
    const PeriodicGradientLattice2d shatterWarpX = buildPeriodicGradientLattice2d(12, 12, 42641U);
    const PeriodicGradientLattice2d shatterWarpY = buildPeriodicGradientLattice2d(12, 12, 42967U);
    const PeriodicGradientLattice2d screeMoundLow = buildPeriodicGradientLattice2d(4, 4, 49157U);
    const PeriodicGradientLattice2d screeMoundMiddle = buildPeriodicGradientLattice2d(9, 9, 49663U);
    const PeriodicGradientLattice2d screeMoundHigh = buildPeriodicGradientLattice2d(19, 19, 50177U);
    const PeriodicGradientLattice2d rockSurfaceLow = buildPeriodicGradientLattice2d(18, 18, 43133U);
    const PeriodicGradientLattice2d rockSurfaceMiddle = buildPeriodicGradientLattice2d(36, 36, 43651U);
    const PeriodicGradientLattice2d rockSurfaceHigh = buildPeriodicGradientLattice2d(72, 72, 44149U);
    const PeriodicGradientLattice2d gritMicro = buildPeriodicGradientLattice2d(128, 128, 45161U);

    // Well-distributed wildly mixed anisotropic scales: angular slabs, scattered scree shards, fine gravel pebbles.
    const PeriodicVoronoiLattice2d largeRockFragments = buildPeriodicVoronoiLattice2d(8, 5, 0.94f, 46171U);
    const PeriodicVoronoiLattice2d mediumScreeShards = buildPeriodicVoronoiLattice2d(14, 18, 0.94f, 47189U);
    const PeriodicVoronoiLattice2d fineAngularGravel = buildPeriodicVoronoiLattice2d(32, 27, 0.94f, 48193U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpX = samplePeriodicGradientNoise2d(coarseWarpX, normalizedX, normalizedY) * 0.056f +
                            samplePeriodicGradientNoise2d(shatterWarpX, normalizedX, normalizedY) * 0.022f;
        const float warpY = samplePeriodicGradientNoise2d(coarseWarpY, normalizedX, normalizedY) * 0.056f +
                            samplePeriodicGradientNoise2d(shatterWarpY, normalizedX, normalizedY) * 0.022f;

        const PeriodicDetailVoronoiSample largeSample =
            samplePeriodicVoronoi2d(largeRockFragments, normalizedX + warpX + 0.37f, normalizedY + warpY + 0.61f);
        const PeriodicDetailVoronoiSample mediumSample = samplePeriodicVoronoi2d(
            mediumScreeShards, normalizedX + warpX * 0.82f + 0.73f, normalizedY + warpY * 0.82f + 0.19f);
        const PeriodicDetailVoronoiSample fineSample = samplePeriodicVoronoi2d(
            fineAngularGravel, normalizedX + warpX * 0.48f + 0.13f, normalizedY + warpY * 0.48f + 0.83f);

        const AngularShardEvaluation largeShard =
            evaluateAngularRockShard(largeSample, 0.62f, 0.42f, 0.50f, 0.175f, -0.05f);
        const AngularShardEvaluation mediumShard =
            evaluateAngularRockShard(mediumSample, 0.36f, 0.24f, 0.42f, 0.165f, 0.01f);
        const AngularShardEvaluation fineGravel =
            evaluateAngularRockShard(fineSample, 0.14f, 0.12f, 0.28f, 0.160f, 0.08f);

        AngularShardEvaluation winner = fineGravel;
        if (mediumShard.elevation >= winner.elevation) {
            winner = mediumShard;
        }
        if (largeShard.elevation >= winner.elevation) {
            winner = largeShard;
        }

        const float gravelMoundUndulation = samplePeriodicFractalNoise2d(
            normalizedX + warpX * 0.45f, normalizedY + warpY * 0.45f, screeMoundLow, screeMoundMiddle, screeMoundHigh);
        const float fracturedGrain = samplePeriodicRidgedNoise2d(normalizedX + warpX * 0.3f, normalizedY + warpY * 0.3f,
                                                                 rockSurfaceLow, rockSurfaceMiddle, rockSurfaceHigh);
        const float fineGrit = samplePeriodicGradientNoise2d(gritMicro, normalizedX, normalizedY);

        // Undulating gritty rubble matrix fills inter-clast voids so scree reads as loose pebbles rather than cracks.
        const float interClastPocket = 1.0f - smoothstepRange(0.18f, 0.42f, winner.elevation);
        const float moundOffset = gravelMoundUndulation * 0.12f;
        const float roundedGravelBump =
            std::max(0.0f, 1.0f - fineSample.nearestDistance * 1.45f) * (0.04f + 0.05f * fineSample.facetElevation);
        const float dustyUnderbed =
            0.16f + fracturedGrain * 0.14f + moundOffset + roundedGravelBump + fineGrit * 0.024f;
        const float shardHeight = winner.elevation + moundOffset * 0.72f +
                                  (fracturedGrain - 0.5f) * 0.16f * (1.0f - interClastPocket) + fineGrit * 0.022f;
        const float heightSample = std::max(dustyUnderbed, shardHeight);

        const float albedoSample = 0.50f + (winner.mineralTone - 0.5f) * 0.30f + winner.edgeLipWear * 0.08f +
                                   (fracturedGrain - 0.5f) * 0.14f + gravelMoundUndulation * 0.05f -
                                   interClastPocket * 0.06f;
        const float roughnessSample =
            0.52f + winner.roughnessBias + fineGrit * 0.09f - winner.edgeLipWear * 0.06f + interClastPocket * 0.12f;

        field.heightValues[texelIndex] = heightSample;
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.20f, 0.80f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.22f, 0.86f);
        field.extraEdgeWearValues[texelIndex] =
            std::clamp(winner.edgeLipWear * (1.0f - interClastPocket) * 0.75f, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] = std::clamp(1.0f - interClastPocket * 0.14f, 0.82f, 1.0f);
    });
    return field;
}

SurfaceDetailHeightField generateSoilLoamTurfDetailField() {
    SurfaceDetailHeightField field = allocateSurfaceDetailHeightField(8.0f, 10.5f, 7.0f, true);

    // Broadband organic domain-warped fBM prevents both dot-grid periodicity and obvious single-blob tiling.
    const PeriodicGradientLattice2d organicWarpLowX = buildPeriodicGradientLattice2d(4, 4, 51109U);
    const PeriodicGradientLattice2d organicWarpLowY = buildPeriodicGradientLattice2d(4, 4, 51613U);
    const PeriodicGradientLattice2d organicWarpFineX = buildPeriodicGradientLattice2d(10, 10, 52121U);
    const PeriodicGradientLattice2d organicWarpFineY = buildPeriodicGradientLattice2d(10, 10, 52639U);

    const PeriodicGradientLattice2d turfPatchLow = buildPeriodicGradientLattice2d(5, 5, 53129U);
    const PeriodicGradientLattice2d turfPatchMiddle = buildPeriodicGradientLattice2d(11, 11, 53657U);
    const PeriodicGradientLattice2d turfPatchHigh = buildPeriodicGradientLattice2d(23, 23, 54139U);

    const PeriodicGradientLattice2d soilCrumbLow = buildPeriodicGradientLattice2d(14, 14, 54667U);
    const PeriodicGradientLattice2d soilCrumbMiddle = buildPeriodicGradientLattice2d(29, 29, 55147U);
    const PeriodicGradientLattice2d soilCrumbHigh = buildPeriodicGradientLattice2d(58, 58, 55661U);
    const PeriodicGradientLattice2d humusMicroGrain = buildPeriodicGradientLattice2d(112, 112, 56167U);

    // Tactile swirled multi-directional fine meadow grass and moss blade fibers.
    const PeriodicGradientLattice2d fiberSwirl = buildPeriodicGradientLattice2d(12, 12, 56681U);
    const PeriodicGradientLattice2d fiberPrimary = buildPeriodicGradientLattice2d(52, 16, 57173U);
    const PeriodicGradientLattice2d fiberSecondary = buildPeriodicGradientLattice2d(18, 56, 57689U);
    const PeriodicGradientLattice2d fiberCross = buildPeriodicGradientLattice2d(40, 40, 58189U);

    const PeriodicVoronoiLattice2d scatteredPebbles = buildPeriodicVoronoiLattice2d(19, 17, 0.94f, 60209U);

    evaluatePeriodicSurfaceDetailGrid([&](std::size_t texelIndex, float normalizedX, float normalizedY) {
        const float warpX = samplePeriodicGradientNoise2d(organicWarpLowX, normalizedX, normalizedY) * 0.068f +
                            samplePeriodicGradientNoise2d(organicWarpFineX, normalizedX, normalizedY) * 0.022f;
        const float warpY = samplePeriodicGradientNoise2d(organicWarpLowY, normalizedX, normalizedY) * 0.068f +
                            samplePeriodicGradientNoise2d(organicWarpFineY, normalizedX, normalizedY) * 0.022f;
        const float warpedX = normalizedX + warpX;
        const float warpedY = normalizedY + warpY;

        // Tactile damp humus crevices and crumbly loam aggregates smoothly occupying [0.04 .. 0.38].
        const float earthClumpNoise =
            samplePeriodicFractalNoise2d(warpedX, warpedY, soilCrumbLow, soilCrumbMiddle, soilCrumbHigh);
        const float earthCrumbRidges = samplePeriodicRidgedNoise2d(
            normalizedX + warpX * 0.5f, normalizedY + warpY * 0.5f, soilCrumbLow, soilCrumbMiddle, soilCrumbHigh);
        const float microHumus = samplePeriodicGradientNoise2d(humusMicroGrain, normalizedX, normalizedY);
        const float humusCrevice = 1.0f - smoothstepRange(-0.52f, -0.08f, earthClumpNoise);
        const float soilElevation = std::clamp(0.19f + earthClumpNoise * 0.13f + (earthCrumbRidges - 0.5f) * 0.16f +
                                                   microHumus * 0.036f - humusCrevice * 0.06f,
                                               0.04f, 0.38f);

        // Sparse tiny rounded mineral pebbles embedded organically in exposed loam.
        const PeriodicDetailVoronoiSample pebble = samplePeriodicVoronoi2d(
            scatteredPebbles, normalizedX + warpX * 0.55f + 0.47f, normalizedY + warpY * 0.55f + 0.17f);
        const float pebbleMask = smoothstepRange(0.86f, 0.94f, pebble.variantScalar) *
                                 (1.0f - smoothstepRange(0.06f, 0.22f, pebble.nearestDistance));
        const float pebbleElevation = 0.22f + pebbleMask * (0.18f + pebble.facetElevation * 0.08f);

        // Broadband organic fibrous meadow grass and moss aggregates smoothly filling [0.45 .. 0.98].
        const float organicTurfField =
            samplePeriodicGradientNoise2d(turfPatchLow, warpedX, warpedY) * 0.38f +
            samplePeriodicGradientNoise2d(turfPatchMiddle, warpedX + 0.23f, warpedY + 0.41f) * 0.38f +
            samplePeriodicGradientNoise2d(turfPatchHigh, normalizedX + warpX * 0.6f, normalizedY + warpY * 0.6f) *
                0.24f;
        const float smoothTurfBlend = smoothstepRange(-0.18f, 0.16f, organicTurfField);

        const float swirlOffset = samplePeriodicGradientNoise2d(fiberSwirl, normalizedX, normalizedY) * 0.028f;
        const float strandOne = 1.0f - std::abs(samplePeriodicGradientNoise2d(fiberPrimary, normalizedX + swirlOffset,
                                                                              normalizedY - swirlOffset));
        const float strandTwo = 1.0f - std::abs(samplePeriodicGradientNoise2d(fiberSecondary, normalizedX - swirlOffset,
                                                                              normalizedY + swirlOffset));
        const float strandThree =
            1.0f - std::abs(samplePeriodicGradientNoise2d(fiberCross, normalizedX + swirlOffset * 0.6f,
                                                          normalizedY + swirlOffset * 0.6f));
        const float fibrousBlades = std::clamp(strandOne * strandOne * 0.42f + strandTwo * strandTwo * 0.38f +
                                                   strandThree * strandThree * 0.20f,
                                               0.0f, 1.0f);
        const float turfTargetElevation = std::clamp(0.45f + smoothstepRange(-0.16f, 0.58f, organicTurfField) * 0.22f +
                                                         fibrousBlades * 0.30f + microHumus * 0.025f,
                                                     0.45f, 0.98f);

        const float pebbleWeight = smoothstepRange(0.10f, 0.48f, pebbleMask) * (1.0f - smoothTurfBlend * 0.90f);
        const float soilWithPebbleHeight =
            soilElevation + (std::max(pebbleElevation, soilElevation) - soilElevation) * pebbleWeight;
        const float finalElevation =
            soilWithPebbleHeight + (turfTargetElevation - soilWithPebbleHeight) * smoothTurfBlend;

        const float soilAlbedo = 0.45f + earthClumpNoise * 0.09f + (earthCrumbRidges - 0.5f) * 0.08f +
                                 microHumus * 0.055f - humusCrevice * 0.08f;
        const float pebbleAlbedo = 0.58f + (pebble.mineralTone - 0.5f) * 0.14f;
        const float turfAlbedo = 0.52f + organicTurfField * 0.07f + fibrousBlades * 0.15f + microHumus * 0.04f;
        const float soilOrPebbleAlbedo = soilAlbedo + (pebbleAlbedo - soilAlbedo) * pebbleWeight;
        const float albedoSample = soilOrPebbleAlbedo + (turfAlbedo - soilOrPebbleAlbedo) * smoothTurfBlend;

        const float soilRoughness = 0.50f - humusCrevice * 0.07f + microHumus * 0.08f - pebbleWeight * 0.09f;
        const float turfRoughness = 0.60f + (1.0f - fibrousBlades) * 0.14f;
        const float roughnessSample = soilRoughness + (turfRoughness - soilRoughness) * smoothTurfBlend;

        const float edgeHighlight =
            pebbleWeight * 0.30f + smoothTurfBlend * smoothstepRange(0.45f, 0.88f, fibrousBlades) * 0.48f;
        const float soilCreviceOcclusion = 1.0f - humusCrevice * 0.20f * (1.0f - pebbleWeight);
        const float turfCreviceOcclusion = 0.84f + fibrousBlades * 0.16f;
        const float creviceOcclusion =
            soilCreviceOcclusion + (turfCreviceOcclusion - soilCreviceOcclusion) * smoothTurfBlend;

        field.heightValues[texelIndex] = std::clamp(finalElevation, 0.0f, 1.0f);
        field.albedoModulationValues[texelIndex] = std::clamp(albedoSample, 0.22f, 0.78f);
        field.roughnessOffsetValues[texelIndex] = std::clamp(roughnessSample, 0.24f, 0.84f);
        field.extraEdgeWearValues[texelIndex] = std::clamp(edgeHighlight, 0.0f, 1.0f);
        field.extraCreviceOcclusionValues[texelIndex] = std::clamp(creviceOcclusion, 0.74f, 1.0f);
    });
    return field;
}

} // namespace derivean::render::world
