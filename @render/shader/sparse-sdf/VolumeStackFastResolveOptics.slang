// Cohesive Band A Fast-Resolve optical helpers (259 lines): evaluates single-point Pass 4a/4b optical masks
// (columnar cell albedo, distant megablock protrusion mask, faceted block tint) and packs ResolvedSurfaceSample without
// linking Pass 4b Voronoi neighbor loops, 2x2x2 polyhedron loops, 18-cell megablock loops, or 4-tap VolumeStack SDFs.
#pragma once

#include "planet-surface/PlanetChartProjectionCommon.slang"
#include "sparse-sdf/VolumeStackMantle.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

FractureBreakupResult evaluateFastDistantFractureOptics(SparseSdfGridUniforms grid, float3 hitChartPointMeters,
                                                        float3 hitChartNormalUnit, float baseSignedDistanceMeters,
                                                        float erodedSignedDistanceMeters,
                                                        GpuColumnContextCell columnContext,
                                                        GpuGeologicalStackRecipe recipe,
                                                        StratigraphicWarpSample warpSample,
                                                        StratigraphicHorizonSample horizonSample,
                                                        float bandACarvingEnvelope) {
    FractureBreakupResult result;
    result.signedDistanceMeters = erodedSignedDistanceMeters;
    result.fractureProximity = warpSample.faultProximity * bandACarvingEnvelope;
    result.exposedBlockRockMask = 0.0;
    result.blockAlbedoModulation = 1.0;
    result.blockMineralTintBias = 0.0;

    // 1. Lightweight single-point Pass 4a conjugate joint proximity (no gradients, no Pass 4b SDF loops).
    const uint jointSetCount = uint(round(max(recipe.pass3ArchAndPrecipitate.w, 0.0)));
    const float fractureAperture = max(recipe.pass4FracturePrimary.w, 0.0);
    const float columnarWeight = saturate(recipe.pass4ColumnarCooling.x);
    if (jointSetCount > 0u && fractureAperture > 1.0e-4) {
        const float fractureGate = evaluateConjugateFractureGate(
            erodedSignedDistanceMeters, columnContext, recipe, warpSample, horizonSample, bandACarvingEnvelope);
        if (fractureGate > 1.0e-4) {
            const float jointDipRadians = clamp(recipe.pass4FracturePrimary.z, 0.35, 1.56);
            float sineDip;
            float cosineDip;
            sincos(jointDipRadians, sineDip, cosineDip);
            const float3 warpedPoint = warpSample.warpedChartPointMeters;
            const float3 localWorldPointMeters =
                grid.anchorWorldFractionAndSeedHigh.xyz +
                warpedPoint.x * grid.chartEastWorldAndRadius.xyz +
                warpedPoint.y * grid.chartUpWorldAndBandACutout.xyz +
                warpedPoint.z * grid.chartSouthWorldAndBandAOuter.xyz;
            const float bevelMeters = max(recipe.pass4And5Talus.y, 0.02);
            const PrecomputedJointPlaneAxis planeZero = buildPrecomputedJointPlaneAxis(
                grid, normalize(warpSample.dipChartUnit * sineDip + float3(0.0, cosineDip, 0.0)),
                recipe.pass4FracturePrimary.x);
            float proximity = 0.0;
            const float creviceDepth = evaluatePrecomputedJointPlaneCreviceDepth(
                localWorldPointMeters, planeZero, fractureAperture, bevelMeters, proximity);
            if (creviceDepth > 0.0) {
                result.fractureProximity = saturate(max(result.fractureProximity, proximity * fractureGate));
            }
        }
    }

    // 2. Fast distant Pass 4b optical parity (zero Loop-2 neighbors, zero 2x2x2 polyhedra, zero 18-cell megablocks).
    const float dryActiveWeight =
        saturate(columnContext.gatesAndExposure.z) * bandACarvingEnvelope * (1.0 - saturate(columnContext.macroCoupling.x));
    if (dryActiveWeight <= 1.0e-3) {
        return result;
    }
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);

    if (columnarWeight > 1.0e-3) {
        const float activeColumnarWeight = columnarWeight * dryActiveWeight * smoothstep(0.06, 0.24, slopeGradient);
        if (activeColumnarWeight > 1.0e-3) {
            const float cellRadiusMeters = clamp(recipe.pass4ColumnarCooling.y, 0.25, 1.10);
            const float cellSpacingMeters = cellRadiusMeters * 1.94;
            const float fanTiltStrength = saturate(recipe.pass4ColumnarCooling.z);
            float2 fanDisplacementXZ = float2(0.0, 0.0);
            if (fanTiltStrength > 1.0e-4) {
                const float3 rawValues = evaluateWorldLockedNoiseSignedTriple(
                    grid, hitChartPointMeters, 64.0, 0x50524931u, 0u, 0x50524932u, false);
                fanDisplacementXZ = float2(rawValues.x, rawValues.z) * (fanTiltStrength * 11.5);
            }
            const WorldLockedCoolingPlaneFrame coolingFrame =
                buildWorldLockedCoolingPlaneFrame(grid, cellSpacingMeters);
            const float2 coolingCoordinate = projectChartXZToCoolingPlaneUnits(
                coolingFrame, grid, hitChartPointMeters.xz + fanDisplacementXZ);
            const int baseRow = int(floor(coolingCoordinate.y / 0.8660254));
            const float baseOddShift = (baseRow & 1) != 0 ? 0.5 : 0.0;
            const int baseColumn = int(floor(coolingCoordinate.x - baseOddShift));
            int2 winningCell = int2(baseColumn, baseRow) + coolingFrame.anchorCellOrigin;
            float closestSquared = 1.0e9;
            float secondClosestSquared = 1.0e9;
            [unroll]
            for (int rowOffset = -1; rowOffset <= 1; ++rowOffset) {
                const int candidateRow = baseRow + rowOffset;
                [unroll]
                for (int columnOffset = -1; columnOffset <= 1; ++columnOffset) {
                    const int2 candidateCell = int2(baseColumn + columnOffset, candidateRow);
                    const float2 deltaUnits =
                        computeHexagonalSeedCenterUnitsWorld(candidateCell, coolingFrame.anchorCellOrigin, planetSeed) -
                        coolingCoordinate;
                    const float distanceSquared = dot(deltaUnits, deltaUnits);
                    if (distanceSquared < closestSquared) {
                        secondClosestSquared = closestSquared;
                        closestSquared = distanceSquared;
                        winningCell = candidateCell + coolingFrame.anchorCellOrigin;
                    } else if (distanceSquared < secondClosestSquared) {
                        secondClosestSquared = distanceSquared;
                    }
                }
            }
            const float edgeApproximateMeters =
                0.5 * (sqrt(secondClosestSquared) - sqrt(closestSquared)) * cellSpacingMeters;
            const float jointHalfWidthMeters = clamp(cellRadiusMeters * 0.028, 0.011, 0.018);
            const float hairlineJointMask = 1.0 - smoothstep(0.0, jointHalfWidthMeters * 3.6, edgeApproximateMeters);
            const float columnAlbedoHash =
                hashPrismaticCellUnitFloat(int3(winningCell.x, 67, winningCell.y), planetSeed ^ 0x414C4231u);
            const float columnTintHash =
                hashPrismaticCellUnitFloat(int3(winningCell.x, 71, winningCell.y), planetSeed ^ 0x54494E54u);
            const float columnFreshnessHash =
                hashPrismaticCellUnitFloat(int3(winningCell.x, 83, winningCell.y), planetSeed ^ 0x46525348u);
            const float crownTopMask = smoothstep(0.62, 0.88, hitChartNormalUnit.y);
            const float weatheredCrownBoost = lerp(1.0, lerp(1.03, 1.14, columnFreshnessHash), crownTopMask);
            const float creviceDarkening = lerp(1.0, 0.78, hairlineJointMask * 0.42);
            result.fractureProximity = max(result.fractureProximity, hairlineJointMask * activeColumnarWeight * 0.82);
            result.exposedBlockRockMask =
                max(result.exposedBlockRockMask, activeColumnarWeight * lerp(0.28, 1.0, columnFreshnessHash));
            result.blockAlbedoModulation = lerp(
                1.0, lerp(0.78, 1.32, columnAlbedoHash) * weatheredCrownBoost * creviceDarkening, activeColumnarWeight);
            result.blockMineralTintBias =
                (lerp(-0.85, 0.75, columnTintHash) + 0.30 * crownTopMask * columnFreshnessHash -
                 0.25 * hairlineJointMask) *
                activeColumnarWeight;
        }
    }

    const float iceColdGate = 1.0 - smoothstep(270.0, 276.0, columnContext.tectonicAndClimate.z);
    const float activeGlacialIceMask =
        smoothstep(0.05, 0.55, max(recipe.pass5Cryosphere.y, 0.0) * saturate(columnContext.macroCoupling.z)) *
        iceColdGate;
    const float facetedGate = saturate(recipe.pass4FacetedAndMegablocks.x) * (1.0 - 0.85 * columnarWeight) *
                              smoothstep(0.28, 1.05, slopeGradient) * (1.0 - 0.75 * activeGlacialIceMask) *
                              dryActiveWeight;
    if (facetedGate > 1.0e-3) {
        // Use smooth world-locked continuous rock-block mineral variation (zero unwarped 3D cube-grid diamond
        // checkerboards on curved shaded cliff faces while preserving natural mineral & albedo breakup).
        const float blockScaleMeters = clamp(recipe.pass4FacetedAndMegablocks.y, 2.2, 9.0);
        const float3 domainWarpMeters =
            evaluateWorldLockedNoiseSignedTriple(grid, hitChartPointMeters, blockScaleMeters * 3.2, 0x46414351u,
                                                 0x46414352u, 0x46414353u, true) *
            (blockScaleMeters * 0.65);
        const float3 warpedPointMeters = hitChartPointMeters + domainWarpMeters;
        const float blockVariationPrimary =
            evaluateExactWorldLockedNoiseSigned(grid, warpedPointMeters, blockScaleMeters * 1.45, 0x46414335u);
        const float blockVariationBroad =
            evaluateExactWorldLockedNoiseSigned(grid, warpedPointMeters, blockScaleMeters * 3.8, 0x46414336u);
        const float smoothBlockTone = saturate(0.5 + 0.36 * blockVariationPrimary + 0.24 * blockVariationBroad);
        result.exposedBlockRockMask = max(result.exposedBlockRockMask, facetedGate * 0.85);
        result.blockAlbedoModulation =
            lerp(result.blockAlbedoModulation, lerp(0.89, 1.12, smoothBlockTone), facetedGate);
        result.blockMineralTintBias =
            lerp(result.blockMineralTintBias, lerp(-0.24, 0.24, smoothBlockTone), facetedGate);
    }

    const float megablockWeight = saturate(recipe.pass4FacetedAndMegablocks.z) * (1.0 - 0.75 * columnarWeight);
    const float megablockGate =
        megablockWeight * (1.0 - smoothstep(0.52, 1.05, slopeGradient)) * (1.0 - 0.85 * activeGlacialIceMask) *
        dryActiveWeight;
    if (megablockGate > 1.0e-3) {
        // Bound smooth surficial mantle ceiling (soil + talus + snow + smooth-min fillet) so sloped hillsides are
        // never misclassified as protruding megablocks (zero voxel-grid sawtooth zippers or smears).
        const float soilCap = min(max(recipe.pass5Soil.y, 0.0), max(columnContext.surficialThicknesses.x, 0.0) + 0.25);
        const float expectedSoil = soilCap * (1.0 - smoothstep(0.42, 0.88, slopeGradient)) *
                                   saturate(columnContext.gatesAndExposure.x);
        const float talusRepose = max(recipe.pass4And5Talus.z, 0.35);
        const float talusActivity = max(
            smoothstep(0.16, 0.44, slopeGradient) *
                (1.0 - smoothstep(talusRepose * 0.65, talusRepose * 1.35, slopeGradient)) * 0.85,
            saturate(columnContext.macroCoupling.y));
        const float expectedTalus = min(max(recipe.pass4And5Talus.w, 0.0) * (1.0 - 0.85 * columnarWeight) * talusActivity, 0.60);
        const float expectedSnow =
            min(max(recipe.pass5Cryosphere.x, 0.0), max(columnContext.surficialThicknesses.y, 0.0) + 0.35) *
            (1.0 - smoothstep(268.0, 276.0, columnContext.tectonicAndClimate.z)) *
            (1.0 - smoothstep(0.65, 1.22, slopeGradient)) * 0.45;
        const float filletSlack = (expectedSoil > 0.01 && expectedTalus > 0.01) ? 0.34 : 0.22;
        const float mantleCeiling = (max(expectedSoil, expectedTalus) + expectedSnow + filletSlack) * bandACarvingEnvelope;
        const float protrusionMask = smoothstep(mantleCeiling + 0.18, mantleCeiling + 0.48, baseSignedDistanceMeters);
        const float terrainUpCosine = rsqrt(1.0 + slopeGradient * slopeGradient);
        const float flankMask = smoothstep(0.18, 0.38, terrainUpCosine - hitChartNormalUnit.y) *
                                smoothstep(mantleCeiling + 0.04, mantleCeiling + 0.24, baseSignedDistanceMeters);
        const float blockDominance = max(protrusionMask, flankMask) * smoothstep(0.02, 0.34, megablockGate);
        result.signedDistanceMeters = min(result.signedDistanceMeters, lerp(result.signedDistanceMeters, 0.0, blockDominance));
        result.exposedBlockRockMask = max(result.exposedBlockRockMask, blockDominance);
        result.blockAlbedoModulation = lerp(result.blockAlbedoModulation, 1.08, blockDominance);
        result.blockMineralTintBias = lerp(result.blockMineralTintBias, -0.14, blockDominance);
    }
    return result;
}

ResolvedSurfaceSample packResolvedVolumeStackSurfaceSample(
    SparseSdfGridUniforms grid, float3 hitChartPointMeters, float3 hitChartNormalUnit, float3 hitOutwardUnit,
    float pixelConeRadiusMeters, float analyticalScaledCurvature, GpuColumnContextCell columnContext,
    StratigraphicWarpSample centerWarpSample, StratigraphicHorizonSample centerHorizonSample,
    DifferentialErosionResult erosionResult, FractureBreakupResult fractureResult, SurficialMantleResult mantleResult,
    uint outputChannelIdentifier, float continuousWaterFlagWeight = -1.0, float overrideTemperatureKelvin = -1.0) {
    const uint columnFlags = (columnContext.packedMetadata >> 24u) & 0xFFu;
    const float moltenPlateFlag = (columnFlags & sparseSdfColumnFlagMoltenPlate) != 0u ? 1.0 : 0.0;
    const float lapseRateKelvinPerMeter = max(grid.activeBrickVerticalBoundsAndLapseRate.w, 0.0);
    const float temperatureKelvin = overrideTemperatureKelvin > 0.0
                                        ? overrideTemperatureKelvin
                                        : max(columnContext.tectonicAndClimate.z -
                                                  lapseRateKelvinPerMeter *
                                                      (hitChartPointMeters.y - columnContext.elevationAndWater.y),
                                              50.0);

    const float discreteWaterFlag = ((columnFlags & sparseSdfColumnFlagHasWater) != 0u) ? 1.0 : 0.0;
    const float4 fluidChannels = unpackFluidChannelsUnorm8x4(columnContext.packedFluidChannels);
    const bool consolidatedSurfaceIce =
        ((columnFlags & sparseSdfColumnFlagConsolidatedSeaIce) != 0u) ||
        (fluidChannels.y > 0.5 && fluidChannels.y >= 0.85 * max(fluidChannels.w, 1.0e-3));
    const float waterCoverageWeight =
        max(continuousWaterFlagWeight >= 0.0 ? saturate(continuousWaterFlagWeight) : discreteWaterFlag,
            smoothstep(0.01, 0.14, max(columnContext.waterDepthMeters, saturate(columnContext.macroCoupling.x) * 0.20)));
    float waterContactProximity = 0.0;
    if (waterCoverageWeight > 1.0e-3 && moltenPlateFlag < 0.5 && !consolidatedSurfaceIce &&
        mantleResult.snowIceCover < 0.65) {
        const float heightAboveWater = max(hitChartPointMeters.y - columnContext.elevationAndWater.z, 0.0);
        waterContactProximity = saturate(1.0 - heightAboveWater / 6.0) * smoothstep(0.0, 1.0, waterCoverageWeight);
    }

    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(hitOutwardUnit, eastTangentUnit, southTangentUnit);
    const float3 worldCurvedNormalUnit = normalize(
        hitChartNormalUnit.x * eastTangentUnit + hitChartNormalUnit.y * hitOutwardUnit +
        hitChartNormalUnit.z * southTangentUnit);

    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float horizontalFootprintMeters = clamp(safeConeRadius / max(abs(hitChartNormalUnit.y), 0.18), 1.0e-3, 64.0);
    const float verticalFootprintMeters =
        clamp(safeConeRadius / max(length(hitChartNormalUnit.xz), 0.18), 1.0e-3, 64.0);

    const float bakedCreviceOcclusion =
        clamp(1.0 - 0.08 * fractureResult.fractureProximity - 0.06 * erosionResult.undercutRecessWeight -
                  0.05 * erosionResult.archWallWeight,
              0.86, 1.0);
    const uint packedMatterClasses = packResolvedMatterClassesAndBlend(
        mantleResult.primaryMatterClass, mantleResult.secondaryMatterClass, mantleResult.secondaryMatterBlend);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(worldCurvedNormalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(mantleResult.linearAlbedoRgb, bakedCreviceOcclusion),
        packUnorm8x4Words(float4(mantleResult.roughness, mantleResult.wetness,
                                 centerHorizonSample.stratigraphicBandPhase, waterContactProximity)),
        packResolvedSampleTemperatureAndChannel(temperatureKelvin, fractureResult.fractureProximity,
                                                moltenPlateFlag > 0.5, outputChannelIdentifier));
    sample.word1 = uint4(
        packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
        packHalf2Words(float2(centerWarpSample.stratigraphicHeightOffsetMeters, analyticalScaledCurvature)),
        packedMatterClasses,
        packSignedVectorAndUnorm8(centerWarpSample.stratigraphicGradientChart, 1.25, centerWarpSample.dipExposure));
    return sample;
}
