// Data-driven SurficialSubstrate -> 3D Surfel propensity & SurfaceAnchorSlot safe-zone/Natural Rest gating (<= 250
// lines): suppresses clutter on sheer cliffs, sharp convex escarpment rims, overhang ceilings, and calm natural rest
// pockets while clustering stones and organic tufts naturally in stable footslope aprons and benches.
// References: Paris et al. (2019); Kokaly et al. (2017); Lekner & Dorf (1988); Bonan (2008); Selby (1993).
#pragma once

#include "gpu-surfels/GpuSurfelProfileSynthesis.slang"
#include "sparse-sdf/EvaluateSurfaceAnchorSlotSdf.slang"
#include "sparse-sdf/SparseSdfClipmapSampling.slang"
#include "sparse-sdf/VolumeStackEvaluate.slang"

void sampleSurfelLocalConvexityAndNeighborSlope(SparseSdfGridUniforms gridUniforms,
                                                ColumnContextClipmapBuffer columnContextClipmap, float2 chartXZ,
                                                float centerElevationMeters, out float localConvexityMetersOut,
                                                out float maximumNeighborSlopeOut) {
    const float2 sampleEast = sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartXZ + float2(2.0, 0.0));
    const float2 sampleWest = sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartXZ + float2(-2.0, 0.0));
    const float2 sampleSouth = sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartXZ + float2(0.0, 2.0));
    const float2 sampleNorth = sampleColumnElevationAndSlope(gridUniforms, columnContextClipmap, chartXZ + float2(0.0, -2.0));
    localConvexityMetersOut = centerElevationMeters - 0.25 * (sampleEast.x + sampleWest.x + sampleSouth.x + sampleNorth.x);
    maximumNeighborSlopeOut = max(max(sampleEast.y, sampleWest.y), max(sampleSouth.y, sampleNorth.y));
}

bool synthesizeDataDrivenSurfelAtSurface(
    SparseSdfGridUniforms gridUniforms, float3 surfaceChartMeters, float3 surfaceChartNormalUnit, uint ringIndex,
    uint deterministicCellSeed, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe stackRecipe,
    VolumeStackStratigraphyBuffer stratigraphyRecords, uint stratigraphyIndex, float localConvexityMeters,
    float maximumNeighborSlope, bool underOverhangRoof, out UnpackedGpuSurfel surfelOut) {
    surfelOut.chartPositionMeters = surfaceChartMeters;
    surfelOut.chartNormalUnit = surfaceChartNormalUnit;
    surfelOut.radiusMeters = 0.06;
    surfelOut.aspectRatio = 1.0;
    surfelOut.azimuthRadians = 0.0;
    surfelOut.shapeProfileCode = gpuSurfelShapeProfileCushion;
    surfelOut.ringIndex = ringIndex;
    surfelOut.organicFoliage = false;
    surfelOut.active = false;
    surfelOut.linearAlbedoRgb = float3(0.1, 0.1, 0.1);
    surfelOut.roughness = 0.85;
    surfelOut.complianceOrWetness = 0.0;

    const float landformStackWeight = saturate(columnContext.gatesAndExposure.z);
    if (landformStackWeight <= 1.0e-3) {
        return false;
    }

    // Overhang ceilings and sheer cliffs (> ~65 deg) carry zero loose surficial clutter or upright tufts.
    const float upwardFacingCosine = surfaceChartNormalUnit.y;
    if (upwardFacingCosine < 0.42) {
        return false;
    }

    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    const bool isMoltenPlate = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u;
    const bool hasActiveFluid = (columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u;
    const float lapseRateKelvinPerMeter = max(gridUniforms.activeBrickVerticalBoundsAndLapseRate.w, 0.0);
    const float temperatureKelvin = max(
        columnContext.tectonicAndClimate.z -
            lapseRateKelvinPerMeter * (surfaceChartMeters.y - columnContext.elevationAndWater.y),
        50.0);
    if (isMoltenPlate || temperatureKelvin > 580.0) {
        return false;
    }

    const float waterDepthMeters =
        hasActiveFluid ? max(columnContext.elevationAndWater.z - surfaceChartMeters.y, 0.0) : 0.0;
    if (waterDepthMeters > 0.75) {
        return false;
    }

    const float solidBedElevationMeters = columnContext.elevationAndWater.x;
    const float columnSlopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float baseSignedDistanceMeters =
        (surfaceChartMeters.y - solidBedElevationMeters) * rsqrt(1.0 + columnSlopeGradient * columnSlopeGradient);
    const StratigraphicWarpSample warpSample =
        evaluateStratigraphicWarp3D(gridUniforms, surfaceChartMeters, columnContext, stackRecipe, 0.12);
    const StratigraphicHorizonSample horizonSample = evaluateStratigraphicHorizons3D(
        stratigraphyRecords, stratigraphyIndex, columnContext, stackRecipe,
        warpSample.stratigraphicDepthBelowReferenceMeters, 0.12);
    DifferentialErosionResult erosionResult = evaluateDifferentialErosion3D(
        gridUniforms, surfaceChartMeters, baseSignedDistanceMeters, columnContext, stackRecipe, warpSample,
        horizonSample, 1.0);
    const SurfaceAnchorSlotSdfResult anchorSlotResult = evaluateSurfaceAnchorSlotSdf3D(
        gridUniforms, surfaceChartMeters, erosionResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext,
        stackRecipe, warpSample, horizonSample, 1.0);
    erosionResult.signedDistanceMeters = anchorSlotResult.signedDistanceMeters;
    erosionResult.undercutRecessWeight =
        max(erosionResult.undercutRecessWeight,
            max(anchorSlotResult.overhangAlcoveWeight, anchorSlotResult.dissolutionCavityWeight));
    erosionResult.archWallWeight = max(erosionResult.archWallWeight, anchorSlotResult.naturalArchWeight);

    const FractureBreakupResult fractureResult = evaluateFractureBreakup3D(
        gridUniforms, surfaceChartMeters, erosionResult.signedDistanceMeters, columnContext, stackRecipe, warpSample,
        horizonSample, 1.0);
    const SurficialMantleResult mantleResult = evaluateSurficialMantle3D(
        gridUniforms, surfaceChartMeters, fractureResult.signedDistanceMeters, baseSignedDistanceMeters, columnContext,
        stackRecipe, horizonSample, erosionResult, fractureResult, 1.0, true, float4(-1.0, 0.0, 0.0, 0.0),
        surfaceChartNormalUnit);

    const float naturalRestWeight = evaluateSurfaceAnchorNaturalRestWeight(gridUniforms, surfaceChartMeters);
    float footslopePocketBoost = 0.0;
    const float clastSafeZoneWeight = evaluateSurfaceAnchorClastSafeZoneWeight(
        surfaceChartNormalUnit, localConvexityMeters, maximumNeighborSlope, erosionResult.undercutRecessWeight,
        naturalRestWeight, footslopePocketBoost);

    const float trueSlopeTangent = length(surfaceChartNormalUnit.xz) / max(upwardFacingCosine, 0.10);
    const float vegetationCover = saturate(columnContext.surficialThicknesses.z);
    const float soilRetention = saturate(columnContext.gatesAndExposure.x);
    const float soilThicknessMeters = max(columnContext.surficialThicknesses.x, 0.0);
    const float snowIceCover = saturate(mantleResult.snowIceCover);
    const float wetness = saturate(mantleResult.wetness);
    const float debrisCover = saturate(columnContext.macroCoupling.y);
    const float brittleDamage = saturate(columnContext.tectonicAndClimate.y);
    const float fluidMask = saturate(columnContext.macroCoupling.x);
    const float submergenceGate = 1.0 - smoothstep(0.02, 0.14, waterDepthMeters);
    const float temperateOrganicGate =
        smoothstep(268.0, 279.0, temperatureKelvin) * (1.0 - smoothstep(314.0, 326.0, temperatureKelvin));
    const float gentleSlopeGate = smoothstep(0.56, 0.84, upwardFacingCosine);
    const float reposeSlopeGate = smoothstep(0.46, 0.72, upwardFacingCosine);
    const float exposedBlockCapAllowance = smoothstep(0.84, 0.96, upwardFacingCosine) * 0.22;
    const float exposedBlockWallSuppression =
        1.0 - saturate(fractureResult.exposedBlockRockMask) * (0.96 - exposedBlockCapAllowance);
    const float roofShadeFoliageAttenuation = underOverhangRoof ? 0.12 : 1.0;
    const float roofShadeSnowAttenuation = underOverhangRoof ? 0.05 : 1.0;
    const float organicNaturalRestScale = lerp(
        1.0, lerp(0.18, 0.56, smoothstep(0.25, 0.65, vegetationCover)), smoothstep(0.58, 0.88, naturalRestWeight));

    const float macroPatch =
        0.5 + 0.5 * evaluateWorldLockedNoiseSigned(gridUniforms, surfaceChartMeters, 4.2, 0x51A2C3u);
    const float mediumPatch =
        0.5 + 0.5 * evaluateWorldLockedNoiseSigned(gridUniforms, surfaceChartMeters, 1.35, 0x94B7E1u);
    const float finePatch =
        0.5 + 0.5 * evaluateWorldLockedNoiseSigned(gridUniforms, surfaceChartMeters, 0.48, 0xC83F29u);

    const SurfaceMatterOpticalRow substrateMatterRow = lookupSurfaceMatterOpticalRow(mantleResult.primaryMatterClass);
    const float organicTurfAffinity =
        saturate(vegetationCover * 1.18 + substrateMatterRow.organicCoverAffinity) * temperateOrganicGate *
        (1.0 - snowIceCover) * submergenceGate * exposedBlockWallSuppression;

    // 1. Slender compliant foliage tufts (never under solid overhang roofs, gently thinned in natural rest clearings).
    const float foliageTuftWeight =
        organicTurfAffinity * saturate(soilRetention * 0.88 + smoothstep(0.06, 0.42, soilThicknessMeters) * 0.48) *
        gentleSlopeGate * (1.0 - fluidMask * 0.88) * lerp(0.50, 1.0, macroPatch) * lerp(0.60, 1.0, mediumPatch) *
        roofShadeFoliageAttenuation * organicNaturalRestScale * 1.25;

    // 2. Compact moss, heather, and alpine bryophyte cushions (sheltered benches and damp rock ledges).
    const float bareRockWetLedgeGate = smoothstep(0.56, 0.86, upwardFacingCosine);
    const float moistColonyBoost =
        saturate(wetness * 0.36 * bareRockWetLedgeGate + vegetationCover * 0.80) *
        smoothstep(264.0, 275.0, temperatureKelvin) * (1.0 - smoothstep(312.0, 324.0, temperatureKelvin)) *
        (1.0 - snowIceCover) * submergenceGate * exposedBlockWallSuppression;
    const float cushionOrganicWeight =
        max(organicTurfAffinity * 0.82 * reposeSlopeGate, moistColonyBoost * 0.46) * lerp(0.45, 1.0, macroPatch) *
        (0.68 + 0.32 * mediumPatch) * organicNaturalRestScale;

    // 3. Grounded angular scree, talus clasts, and cobbles strictly gated to safe footslope/bench anchor zones.
    const float screeMatterAffinity = substrateMatterRow.granularClastAffinity;
    const float streamBarPebbleAffinity =
        saturate(max(fluidMask, wetness) * smoothstep(0.52, 0.88, upwardFacingCosine) *
                 (1.0 - smoothstep(0.40, 0.72, waterDepthMeters)));
    const float talusSlopeBand =
        smoothstep(0.18, 0.50, trueSlopeTangent) * (1.0 - smoothstep(0.74, 1.18, trueSlopeTangent));
    const float aridRegolithAffinity =
        (1.0 - vegetationCover) * (1.0 - snowIceCover) * smoothstep(0.48, 0.78, upwardFacingCosine) *
        saturate(0.55 * brittleDamage + 0.45 * debrisCover);
    const float clastApronClustering = 0.78 + 0.48 * max(footslopePocketBoost, anchorSlotResult.talusApronWeight);
    const float granularClastWeight =
        saturate(max(max(debrisCover * 0.88, screeMatterAffinity),
                     max(streamBarPebbleAffinity * 0.70,
                         max(talusSlopeBand * (0.38 + 0.45 * brittleDamage), aridRegolithAffinity)))) *
        (1.0 - snowIceCover * 0.78) * reposeSlopeGate * clastSafeZoneWeight * clastApronClustering *
        lerp(0.32, 1.0, finePatch);

    // 4. Low organic litter mat or wind-sculpted snow/firn drift clusters.
    const float snowClusterWeight =
        snowIceCover * smoothstep(0.50, 0.84, upwardFacingCosine) * lerp(0.32, 0.76, macroPatch) *
        lerp(0.42, 1.0, mediumPatch) * roofShadeSnowAttenuation * organicNaturalRestScale;
    const float litterMatWeight =
        organicTurfAffinity * saturate(soilRetention) * gentleSlopeGate * (1.0 - foliageTuftWeight * 0.50) *
        organicNaturalRestScale * 0.36;
    const float surfaceMatWeight = max(snowClusterWeight, litterMatWeight);

    const float totalWeight = foliageTuftWeight + cushionOrganicWeight + granularClastWeight + surfaceMatWeight;
    const float peakPropensity =
        max(max(foliageTuftWeight, cushionOrganicWeight), max(granularClastWeight, surfaceMatWeight));
    const float spawnProbability = saturate(peakPropensity * 1.28) * landformStackWeight;
    if (totalWeight <= 1.0e-4 || spawnProbability <= 0.02) {
        return false;
    }

    const float spawnHash = evaluateSurfelHashUnitFloat(deterministicCellSeed ^ 0x13579BDFu);
    if (spawnHash >= spawnProbability) {
        return false;
    }

    finalizeSynthesizedGpuSurfel(surfaceChartMeters, surfaceChartNormalUnit, ringIndex, deterministicCellSeed,
                                 mantleResult, vegetationCover, wetness, macroPatch, mediumPatch, foliageTuftWeight,
                                 cushionOrganicWeight, granularClastWeight, snowClusterWeight, litterMatWeight,
                                 totalWeight, surfelOut);
    return true;
}
