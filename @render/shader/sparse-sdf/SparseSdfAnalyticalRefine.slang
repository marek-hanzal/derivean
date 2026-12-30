// Sub-voxel analytical full 5-pass VolumeStack ray refinement inside near-field Band A (< 48 m) for sharp polygonal
// cooling columns, faceted cliff blocks, embedded 2-12 m megablocks, ledges, overhangs, arches, glaciers, and talus.
// Invoked at most once after the decoupled coarse brick sphere-tracer hits (never inside the 224-step outer loop),
// reusing a single center-cached VolumeStackTetrahedronCache for exact parity with baked bricks, resolve, and Jolt.
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"

float computeClampedSecantMidpointMeters(float lowDistanceMeters, float highDistanceMeters, float lowValueMeters,
                                         float highValueMeters) {
    const float denominator = lowValueMeters - highValueMeters;
    const float fraction = denominator > 1.0e-5 ? clamp(lowValueMeters / denominator, 0.15, 0.85) : 0.5;
    return lerp(lowDistanceMeters, highDistanceMeters, fraction);
}

void updateRootBracketInterval(float sampleDistanceMeters, float sampleValueMeters, inout float lowDistanceInOut,
                               inout float lowValueInOut, inout float highDistanceInOut, inout float highValueInOut) {
    if (sampleValueMeters > 0.0) {
        lowDistanceInOut = sampleDistanceMeters;
        lowValueInOut = sampleValueMeters;
    } else {
        highDistanceInOut = sampleDistanceMeters;
        highValueInOut = sampleValueMeters;
    }
}

bool hasSharpBlockVolumeStackRecipe(GpuGeologicalStackRecipe recipe) {
    return recipe.pass4ColumnarCooling.x > 0.05 || recipe.pass4FacetedAndMegablocks.x > 0.05 ||
           recipe.pass4FacetedAndMegablocks.z > 0.05;
}

float evaluateCachedFivePassDistanceMeters(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                           VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex,
                                           GpuColumnContextCell baseContext, GpuGeologicalStackRecipe recipe,
                                           VolumeStackTetrahedronCache centerCache, float3 coarseHitPointMeters,
                                           float3 samplePointChartMeters, float filterWidthMeters,
                                           float bandACarvingEnvelope, float2 terrainGradientXZ) {
    const float2 localElevationAndSlope =
        sampleColumnElevationAndSlope(grid, clipmapBuffer, samplePointChartMeters.xz);
    GpuColumnContextCell localizedContext = baseContext;
    localizedContext.elevationAndWater.x = localElevationAndSlope.x;
    localizedContext.elevationAndWater.w = max(localElevationAndSlope.y, 0.0);
    return evaluateVolumeStackSignedDistanceFromCenterCache(
        grid, samplePointChartMeters, samplePointChartMeters - coarseHitPointMeters, centerCache, localizedContext,
        recipe, stratigraphyRecords, stratigraphyIndex, filterWidthMeters, bandACarvingEnvelope, terrainGradientXZ);
}

// Refines a coarse brick hit analytically against the full cached 5-pass VolumeStack SDF. Returns true with
// refinedRayDistanceOut on a crisp sub-millimeter hit; returns false with resumeRayDistanceOut when grazing past a
// blurred voxel halo.
bool tryRefineSharpVolumeStackRayHit(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                     GeologicalStackRecipeBuffer stackRecipes,
                                     VolumeStackStratigraphyBuffer stratigraphyRecords, float3 rayOriginChartMeters,
                                     float3 rayDirectionChartUnit, float nearPlaneMeters, float maximumRayDistanceMeters,
                                     float coarseRayDistanceMeters, float hitVoxelSizeMeters,
                                     out float refinedRayDistanceOut, out float resumeRayDistanceOut,
                                     out bool recipeHadSharpBlocksOut) {
    refinedRayDistanceOut = coarseRayDistanceMeters;
    resumeRayDistanceOut = coarseRayDistanceMeters;
    recipeHadSharpBlocksOut = false;

    if (coarseRayDistanceMeters >= 48.0) {
        return true;
    }
    const float3 coarseHitPoint = rayOriginChartMeters + rayDirectionChartUnit * coarseRayDistanceMeters;
    const GpuColumnContextCell baseContext = sampleColumnContextCell(grid, clipmapBuffer, coarseHitPoint.xz);
    const uint packedMetadata = baseContext.packedMetadata;
    const GpuGeologicalStackRecipe recipe =
        loadGeologicalStackRecipeFromBuffer(stackRecipes, packedMetadata & 0x3FFu);
    if (!hasSharpBlockVolumeStackRecipe(recipe)) {
        return true;
    }

    const float carvingEnvelope = computeBandACarvingEnvelope(grid, coarseHitPoint);
    if (carvingEnvelope <= 1.0e-3) {
        return true;
    }
    recipeHadSharpBlocksOut = true;

    const uint stratigraphyIndex = (packedMetadata >> 10u) & 0x3FFu;
    const float canonicalFilterWidthMeters = 0.25;
    const float2 terrainGradientXZ =
        sampleColumnElevationGradientXZ(grid, clipmapBuffer, coarseHitPoint.xz, baseContext.elevationAndWater.x);
    StratigraphicHorizonSample unusedCenterHorizonSample;
    const VolumeStackTetrahedronCache centerCache = prepareVolumeStackTetrahedronCache(
        grid, coarseHitPoint, baseContext, recipe, stratigraphyRecords, stratigraphyIndex, canonicalFilterWidthMeters,
        carvingEnvelope, unusedCenterHorizonSample);

    const float backstepMeters = clamp(hitVoxelSizeMeters * 2.0, 0.24, 0.85);
    const float forwardReachMeters = clamp(hitVoxelSizeMeters * 5.0, 1.80, 3.20);
    float currentDistanceMeters = max(nearPlaneMeters, coarseRayDistanceMeters - backstepMeters);
    const float maximumRefineDistanceMeters = min(maximumRayDistanceMeters, coarseRayDistanceMeters + forwardReachMeters);

    float currentSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
        grid, clipmapBuffer, stratigraphyRecords, stratigraphyIndex, baseContext, recipe, centerCache, coarseHitPoint,
        rayOriginChartMeters + rayDirectionChartUnit * currentDistanceMeters, canonicalFilterWidthMeters,
        carvingEnvelope, terrainGradientXZ);
    [loop]
    for (uint escapeIndex = 0u;
         escapeIndex < 2u && currentSignedDistanceMeters < -0.005 && currentDistanceMeters > nearPlaneMeters;
         ++escapeIndex) {
        currentDistanceMeters = max(nearPlaneMeters, currentDistanceMeters - 0.45);
        currentSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
            grid, clipmapBuffer, stratigraphyRecords, stratigraphyIndex, baseContext, recipe, centerCache,
            coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * currentDistanceMeters,
            canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
    }

    float previousDistanceMeters = currentDistanceMeters;
    float previousSignedDistanceMeters = 1.0;
    float hitSignedDistanceMeters = currentSignedDistanceMeters;
    bool hitAnalytical = false;

    [loop]
    for (uint stepIndex = 0u; stepIndex < 20u && currentDistanceMeters < maximumRefineDistanceMeters; ++stepIndex) {
        const float analyticalSignedDistanceMeters =
            (stepIndex == 0u)
                ? currentSignedDistanceMeters
                : evaluateCachedFivePassDistanceMeters(
                      grid, clipmapBuffer, stratigraphyRecords, stratigraphyIndex, baseContext, recipe, centerCache,
                      coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * currentDistanceMeters,
                      canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
        const float hitToleranceMeters = 0.0015 + 0.00025 * currentDistanceMeters;
        if (analyticalSignedDistanceMeters <= hitToleranceMeters) {
            if (stepIndex == 0u && analyticalSignedDistanceMeters < -0.02) {
                refinedRayDistanceOut = currentDistanceMeters;
                return true;
            }
            hitSignedDistanceMeters = analyticalSignedDistanceMeters;
            hitAnalytical = true;
            break;
        }
        previousDistanceMeters = currentDistanceMeters;
        previousSignedDistanceMeters = analyticalSignedDistanceMeters;
        currentDistanceMeters += max(analyticalSignedDistanceMeters * 0.78, 0.018);
    }

    if (!hitAnalytical) {
        if (previousSignedDistanceMeters < 0.05 && currentDistanceMeters <= coarseRayDistanceMeters + 0.25) {
            refinedRayDistanceOut = currentDistanceMeters;
            return true;
        }
        resumeRayDistanceOut =
            max(currentDistanceMeters, coarseRayDistanceMeters + max(hitVoxelSizeMeters * 0.5, 0.12));
        return false;
    }

    float lowDistanceMeters = previousDistanceMeters;
    float highDistanceMeters = currentDistanceMeters;
    float lowSignedDistanceMeters = max(previousSignedDistanceMeters, 0.0);
    float highSignedDistanceMeters = hitSignedDistanceMeters;
    if (highSignedDistanceMeters >= 0.0) {
        const float probeDistanceMeters = min(highDistanceMeters + 0.014, maximumRefineDistanceMeters);
        const float probeSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
            grid, clipmapBuffer, stratigraphyRecords, stratigraphyIndex, baseContext, recipe, centerCache,
            coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * probeDistanceMeters,
            canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
        if (probeSignedDistanceMeters < highSignedDistanceMeters) {
            lowDistanceMeters = highDistanceMeters;
            lowSignedDistanceMeters = highSignedDistanceMeters;
            highDistanceMeters = probeDistanceMeters;
            highSignedDistanceMeters = probeSignedDistanceMeters;
        }
    }
    if (highSignedDistanceMeters < 0.0 && lowSignedDistanceMeters > 0.0 &&
        highDistanceMeters > lowDistanceMeters + 1.0e-5) {
        [loop]
        for (uint refineIndex = 0u; refineIndex < 4u; ++refineIndex) {
            const float midpointDistanceMeters = computeClampedSecantMidpointMeters(
                lowDistanceMeters, highDistanceMeters, lowSignedDistanceMeters, highSignedDistanceMeters);
            const float midpointSignedDistanceMeters = evaluateCachedFivePassDistanceMeters(
                grid, clipmapBuffer, stratigraphyRecords, stratigraphyIndex, baseContext, recipe, centerCache,
                coarseHitPoint, rayOriginChartMeters + rayDirectionChartUnit * midpointDistanceMeters,
                canonicalFilterWidthMeters, carvingEnvelope, terrainGradientXZ);
            updateRootBracketInterval(midpointDistanceMeters, midpointSignedDistanceMeters, lowDistanceMeters,
                                      lowSignedDistanceMeters, highDistanceMeters, highSignedDistanceMeters);
        }
        refinedRayDistanceOut = 0.5 * (lowDistanceMeters + highDistanceMeters);
    } else {
        refinedRayDistanceOut = highDistanceMeters;
    }
    return true;
}
