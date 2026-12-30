// Lightweight sub-voxel analytical Pass 4b ray refinement for sharp polygonal cooling columns, faceted cliff blocks,
// and embedded 2-12 m megablocks inside near-field Band A (< 48 m). Keeps RaymarchSparseSdfVisibility free of Pass 1-3
// warp/stratigraphy register pressure by caching Pass 4b cell/cleavage bases once per coarse hit (zero extra VRAM).
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackPrismaticAndMegablocks.slang"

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

float evaluateFastSharpBlockDistance(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                     GpuColumnContextCell baseContext, GpuGeologicalStackRecipe recipe,
                                     PrismaticAndMegablockCenterCache centerCache, float3 samplePointChartMeters,
                                     float2 terrainGradientXZ, float bandACarvingEnvelope, float baseSoilMeters) {
    const float2 localElevationAndSlope = sampleColumnElevationAndSlope(grid, clipmapBuffer, samplePointChartMeters.xz);
    const float slopeGradient = max(localElevationAndSlope.y, 0.0);
    const float baseSignedDistanceMeters =
        (samplePointChartMeters.y - localElevationAndSlope.x) * rsqrt(1.0 + slopeGradient * slopeGradient);
    const float stackWeight = saturate(baseContext.gatesAndExposure.z);
    if (stackWeight <= 1.0e-4) {
        return baseSignedDistanceMeters;
    }
    GpuColumnContextCell localizedContext = baseContext;
    localizedContext.elevationAndWater.x = localElevationAndSlope.x;
    localizedContext.elevationAndWater.w = slopeGradient;
    const PrismaticAndMegablockResult pass4B = evaluatePrismaticAndMegablockPass4B(
        grid, samplePointChartMeters, baseSignedDistanceMeters, localizedContext, recipe, bandACarvingEnvelope,
        terrainGradientXZ, centerCache);
    const float gentleSlopeGate = 1.0 - smoothstep(0.42, 0.88, slopeGradient);
    const float soilThicknessMeters =
        baseSoilMeters * gentleSlopeGate * (1.0 - 0.92 * saturate(pass4B.exposedBlockRockMask));
    return lerp(baseSignedDistanceMeters, pass4B.signedDistanceMeters - soilThicknessMeters, stackWeight);
}

// Refines a coarse brick hit analytically against cached Pass 4b geometry. Returns true with refinedRayDistanceOut
// on a crisp sub-millimeter hit; returns false with resumeRayDistanceOut when grazing past a blurred voxel halo.
bool tryRefineSharpVolumeStackRayHit(SparseSdfGridUniforms grid, ColumnContextClipmapBuffer clipmapBuffer,
                                     GeologicalStackRecipeBuffer stackRecipes, float3 rayOriginChartMeters,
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
    const GpuGeologicalStackRecipe recipe =
        loadGeologicalStackRecipeFromBuffer(stackRecipes, baseContext.packedMetadata & 0x3FFu);
    if (!hasSharpBlockVolumeStackRecipe(recipe)) {
        return true;
    }

    const float carvingEnvelope = computeBandACarvingEnvelope(grid, coarseHitPoint);
    if (carvingEnvelope <= 1.0e-3) {
        return true;
    }
    recipeHadSharpBlocksOut = true;

    const float2 terrainGradientXZ =
        sampleColumnElevationGradientXZ(grid, clipmapBuffer, coarseHitPoint.xz, baseContext.elevationAndWater.x);
    const PrismaticAndMegablockCenterCache centerCache =
        preparePrismaticAndMegablockCenterCache3D(grid, coarseHitPoint, baseContext, recipe, true);
    const float temperatureKelvin = baseContext.tectonicAndClimate.z;
    const float thermalSoilGate = smoothstep(255.0, 272.0, temperatureKelvin) *
                                  (1.0 - smoothstep(340.0, 360.0, temperatureKelvin));
    const float baseSoilMeters =
        min(max(recipe.pass5Soil.y, 0.0), max(baseContext.surficialThicknesses.x, 0.0) + 0.25) *
        saturate(baseContext.gatesAndExposure.x) * thermalSoilGate * (1.0 - saturate(baseContext.macroCoupling.x)) *
        carvingEnvelope;

    const float backstepMeters = clamp(hitVoxelSizeMeters * 2.0, 0.24, 0.85);
    const float forwardReachMeters = clamp(hitVoxelSizeMeters * 5.0, 1.80, 3.20);
    float currentDistance = max(nearPlaneMeters, coarseRayDistanceMeters - backstepMeters);
    const float maximumRefineDistance = min(maximumRayDistanceMeters, coarseRayDistanceMeters + forwardReachMeters);

    [unroll]
    for (uint escapeIndex = 0u; escapeIndex < 2u && currentDistance > nearPlaneMeters; ++escapeIndex) {
        const float probeSdf = evaluateFastSharpBlockDistance(
            grid, clipmapBuffer, baseContext, recipe, centerCache,
            rayOriginChartMeters + rayDirectionChartUnit * currentDistance, terrainGradientXZ, carvingEnvelope,
            baseSoilMeters);
        if (probeSdf >= -0.005) {
            break;
        }
        currentDistance = max(nearPlaneMeters, currentDistance - 0.45);
    }

    float previousDistance = currentDistance;
    float previousSdf = 1.0;
    bool hitAnalytical = false;

    [loop]
    for (uint stepIndex = 0u; stepIndex < 20u && currentDistance < maximumRefineDistance; ++stepIndex) {
        const float3 samplePoint = rayOriginChartMeters + rayDirectionChartUnit * currentDistance;
        const float analyticalSdf = evaluateFastSharpBlockDistance(
            grid, clipmapBuffer, baseContext, recipe, centerCache, samplePoint, terrainGradientXZ, carvingEnvelope,
            baseSoilMeters);
        const float hitTolerance = 0.0015 + 0.00025 * currentDistance;
        if (analyticalSdf <= hitTolerance) {
            if (stepIndex == 0u && analyticalSdf < -0.02) {
                refinedRayDistanceOut = currentDistance;
                return true;
            }
            hitAnalytical = true;
            break;
        }
        previousDistance = currentDistance;
        previousSdf = analyticalSdf;
        currentDistance += max(analyticalSdf * 0.90, 0.018);
    }

    if (!hitAnalytical) {
        if (previousSdf < 0.05 && currentDistance <= coarseRayDistanceMeters + 0.25) {
            refinedRayDistanceOut = currentDistance;
            return true;
        }
        resumeRayDistanceOut = max(currentDistance, coarseRayDistanceMeters + max(hitVoxelSizeMeters * 0.5, 0.12));
        return false;
    }

    float lowDistance = previousDistance;
    float highDistance = currentDistance;
    float lowValue = max(previousSdf, 0.0);
    float highValue = evaluateFastSharpBlockDistance(
        grid, clipmapBuffer, baseContext, recipe, centerCache,
        rayOriginChartMeters + rayDirectionChartUnit * highDistance, terrainGradientXZ, carvingEnvelope,
        baseSoilMeters);
    if (highValue >= 0.0) {
        const float probeDistance = min(highDistance + 0.014, maximumRefineDistance);
        const float probeValue = evaluateFastSharpBlockDistance(
            grid, clipmapBuffer, baseContext, recipe, centerCache,
            rayOriginChartMeters + rayDirectionChartUnit * probeDistance, terrainGradientXZ, carvingEnvelope,
            baseSoilMeters);
        if (probeValue < highValue) {
            lowDistance = highDistance;
            lowValue = highValue;
            highDistance = probeDistance;
            highValue = probeValue;
        }
    }
    if (highValue < 0.0 && lowValue > 0.0) {
        [unroll]
        for (uint refineIndex = 0u; refineIndex < 4u; ++refineIndex) {
            const float midDistance = computeClampedSecantMidpointMeters(lowDistance, highDistance, lowValue, highValue);
            const float midValue = evaluateFastSharpBlockDistance(
                grid, clipmapBuffer, baseContext, recipe, centerCache,
                rayOriginChartMeters + rayDirectionChartUnit * midDistance, terrainGradientXZ, carvingEnvelope,
                baseSoilMeters);
            updateRootBracketInterval(midDistance, midValue, lowDistance, lowValue, highDistance, highValue);
        }
        refinedRayDistanceOut = 0.5 * (lowDistance + highDistance);
    } else {
        refinedRayDistanceOut = highDistance;
    }
    return true;
}
