// VolumeStack Pass 3: Differential 3D overhang erosion (soft-bed recess, hard-ledge caprock protrusion, wind/fabric
// anisotropy, precipitate rim lips) and stress-locked 3D basal arch/window aperture carving beneath competent lintels.
#pragma once

#include "sparse-sdf/VolumeStackHorizons.slang"
#include "sparse-sdf/VolumeStackTerrainContacts.slang"
#include "sparse-sdf/VolumeStackWarp.slang"

struct DifferentialErosionResult {
    float signedDistanceMeters;
    float undercutRecessWeight;
    float ledgeProtrusionWeight;
    float archWallWeight;
};

DifferentialErosionResult evaluateDifferentialErosion3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                        float baseSignedDistanceMeters,
                                                        GpuColumnContextCell columnContext,
                                                        GpuGeologicalStackRecipe recipe,
                                                        StratigraphicWarpSample warpSample,
                                                        StratigraphicHorizonSample horizonSample,
                                                        float bandACarvingEnvelope,
                                                        float4 terraceStepProfile = float4(0.0, 0.0, 0.0, 0.0),
                                                        float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0)) {
    DifferentialErosionResult result;
    result.signedDistanceMeters = baseSignedDistanceMeters;
    result.undercutRecessWeight = 0.0;
    result.ledgeProtrusionWeight = 0.0;
    result.archWallWeight = 0.0;

    const float columnarAttenuation = 1.0 - smoothstep(0.15, 0.55, saturate(recipe.pass4ColumnarCooling.x));
    const float carvingGate = saturate(columnContext.gatesAndExposure.y) * saturate(columnContext.gatesAndExposure.z) *
                              bandACarvingEnvelope * columnarAttenuation;
    if (carvingGate <= 1.0e-4) {
        return result;
    }

    const float overhangEnvelope = max(recipe.pass3OverhangAndArch.x, 1.0);
    const float verticalEnvelope =
        1.0 - smoothstep(overhangEnvelope * 0.60, overhangEnvelope * 1.35, abs(baseSignedDistanceMeters));
    if (verticalEnvelope <= 1.0e-4) {
        return result;
    }

    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float cliffWallGate =
        smoothedSlopeGateProfile.x >= 0.0 ? smoothedSlopeGateProfile.x : smoothstep(0.28, 1.05, slopeGradient);
    const float exposureGain = lerp(0.45, 1.0, saturate(columnContext.gatesAndExposure.w));
    // Bound vertical isosurface displacement on sheer near-vertical walls and cap recess/protrusion relative to bed
    // thickness using 7-ring smoothed slope gates so |grad SDF| stays strictly <= 1.65 without severing thin spires.
    const float steepSlopeAttenuation = smoothedSlopeGateProfile.x >= 0.0
                                            ? smoothedSlopeGateProfile.w
                                            : min(1.0, 1.55 * rsqrt(1.0 + slopeGradient * slopeGradient));
    const float safeSubStrataScaleMeters = max(recipe.pass2Horizons.w, 2.2);
    const float boundedRecessCapacityMeters =
        min(min(max(recipe.pass2And3Carving.z, 0.0), 0.17 * safeSubStrataScaleMeters), 0.70);
    const float boundedProtrusionCapacityMeters =
        min(min(max(recipe.pass2And3Carving.w, 0.0), 0.10 * safeSubStrataScaleMeters), 0.44);

    // Soft-bed inward undercut recess vs. hard-bed outward caprock protrusion (gate 3D noises strictly when active!).
    const float softBedFactor = 1.0 - smoothstep(0.08, 0.62, horizonSample.hardness);
    const float hardBedFactor = smoothstep(0.42, 0.94, horizonSample.hardness);
    const float rawRecessAmplitude = boundedRecessCapacityMeters * softBedFactor * cliffWallGate;
    const float rawProtrusionAmplitude = boundedProtrusionCapacityMeters * hardBedFactor * cliffWallGate;
    float recessDepthMeters = 0.0;
    float protrusionMeters = 0.0;
    if (rawRecessAmplitude > 1.0e-4 || rawProtrusionAmplitude > 1.0e-4) {
        const float2 windVector = columnContext.axesChartVectors.zw;
        const float windStrength = saturate(length(windVector) * max(recipe.pass1Anisotropy.w, 0.0));
        const float gullyScale = max(recipe.pass3OverhangAndArch.y, 2.0);
        const float gullyVariation =
            0.65 +
            0.35 * evaluateExactWorldLockedNoiseSigned(grid, warpSample.warpedChartPointMeters, gullyScale, 0xA19273u);
        const float windBoost =
            windStrength > 1.0e-4
                ? lerp(1.0,
                       0.75 + 0.25 * (0.5 + 0.5 * evaluateExactWorldLockedNoiseSigned(
                                                       grid, warpSample.warpedChartPointMeters, gullyScale * 0.55,
                                                       0xB2A384u)),
                       windStrength)
                : 1.0;
        const float commonGain = exposureGain * gullyVariation * windBoost * steepSlopeAttenuation;
        recessDepthMeters = rawRecessAmplitude * commonGain;
        protrusionMeters = rawProtrusionAmplitude * commonGain;
    }

    // Precipitate terrace lip overhang (independent 3D undercut terrace ledge when step profile is supplied, or
    // local fluted rimstone lip fallback for clipmap-free specimens).
    float precipitateLipMeters = 0.0;
    float fluteNoise = 0.65;
    const float maximumLipOverhang = max(recipe.pass3ArchAndPrecipitate.z, 0.0);
    const bool useThreeDimensionalTerraceLedge = maximumLipOverhang > 0.05 && terraceStepProfile.w > 1.0e-4;
    if (maximumLipOverhang > 1.0e-3) {
        fluteNoise = 0.65 + 0.35 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 2.8, 0xC3B495u);
        if (!useThreeDimensionalTerraceLedge) {
            const float lipBand = exp(-baseSignedDistanceMeters * baseSignedDistanceMeters * 1.45);
            precipitateLipMeters = maximumLipOverhang * lipBand * fluteNoise * cliffWallGate * steepSlopeAttenuation;
        }
    }

    float sculptedDistance = baseSignedDistanceMeters +
                             (recessDepthMeters - protrusionMeters - precipitateLipMeters) * carvingGate *
                                 verticalEnvelope;
    result.undercutRecessWeight =
        saturate(recessDepthMeters / max(recipe.pass2And3Carving.z, 0.5)) * cliffWallGate * bandACarvingEnvelope;
    result.ledgeProtrusionWeight = saturate((protrusionMeters + precipitateLipMeters) /
                                            max(recipe.pass2And3Carving.w + maximumLipOverhang, 0.5)) *
                                   cliffWallGate * bandACarvingEnvelope;
    if (useThreeDimensionalTerraceLedge) {
        sculptedDistance = evaluateUndercutTerraceLedge3D(
            chartPointMeters, sculptedDistance, columnContext, recipe, bandACarvingEnvelope, terraceStepProfile,
            fluteNoise, result.undercutRecessWeight, result.ledgeProtrusionWeight);
    }

    // Stress-locked 3D basal alcove overhang recess carved strictly beneath thick competent caprock lintels: uses a
    // bounded strictly-monotonic inward recess (zero hollow eggshell portals, zero parallel paper-curtain strips,
    // smooth C^1 cliff gate, L <= 1.25).
    const float archHeightMeters = recipe.pass3OverhangAndArch.z;
    const float archSpanMeters = recipe.pass3OverhangAndArch.w;
    const float archCellSpacing = recipe.pass3ArchAndPrecipitate.x;
    const float archFloorClearance = recipe.pass3ArchAndPrecipitate.y;
    const float smoothAlcoveCliffGate = smoothstep(0.28, 0.92, cliffWallGate);
    if (archHeightMeters > 0.5 && archSpanMeters > 0.5 && archCellSpacing > 2.0 && smoothAlcoveCliffGate > 1.0e-4) {
        int3 archCell;
        float3 archFraction;
        computeExactWorldLockedLatticeCoordinates(grid, float3(chartPointMeters.x, 0.0, chartPointMeters.z),
                                                  archCellSpacing, archCell, archFraction);
        const uint archSeed = uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ 0x41524348u;
        const float cellPresence = hashLatticeCornerSigned(int3(archCell.x, 0, archCell.z), archSeed);
        if (cellPresence > 0.56) {
            const float2 cellJitter = float2(
                hashLatticeCornerSigned(int3(archCell.x, 1, archCell.z), archSeed) * 0.14,
                hashLatticeCornerSigned(int3(archCell.x, 2, archCell.z), archSeed) * 0.14);
            const float2 localOffsetMeters = (archFraction.xz - float2(0.5, 0.5) - cellJitter) * archCellSpacing;
            const float strikeDistance = abs(dot(localOffsetMeters, warpSample.strikeChartUnit.xz));
            const float dipDistance = abs(dot(localOffsetMeters, warpSample.dipChartUnit.xz));
            const float archFloorMeters = columnContext.elevationAndWater.y + archFloorClearance;
            const float heightInArch = chartPointMeters.y - archFloorMeters;
            const float halfSpan = max(archSpanMeters * 0.5, 0.5);
            const float halfHeight = max(archHeightMeters * 0.5, 0.5);
            const float normalizedX = strikeDistance / halfSpan;
            const float normalizedY = (heightInArch - halfHeight * 0.85) / halfHeight;
            const float radialDistance = sqrt(normalizedX * normalizedX + normalizedY * normalizedY);
            const float floorWeight = smoothstep(0.0, 0.35, heightInArch / halfHeight);
            const float tunnelLength = max(archSpanMeters * 0.90, 3.5);
            const float dipEnvelope = 1.0 - smoothstep(0.45, 1.0, dipDistance / tunnelLength);
            const float alcoveProfile = (1.0 - smoothstep(0.0, 1.0, radialDistance)) * floorWeight * dipEnvelope;
            const float lintelSafety = smoothstep(
                8.0, 18.0, (columnContext.elevationAndWater.x - 4.0) - (archFloorMeters + archHeightMeters));
            const float alcoveDepthMeters = min(halfSpan * 0.28, 0.95) * alcoveProfile * lintelSafety * carvingGate *
                                            smoothAlcoveCliffGate * verticalEnvelope * steepSlopeAttenuation;
            if (alcoveDepthMeters > 1.0e-4) {
                sculptedDistance += alcoveDepthMeters;
                result.archWallWeight = saturate(alcoveDepthMeters * 1.15);
            }
        }
    }

    result.signedDistanceMeters = sculptedDistance;
    return result;
}

struct DifferentialErosionSlowCache {
    bool active;
    float gullyWindMultiplier;
    float fluteNoise;
};

DifferentialErosionSlowCache captureDifferentialErosionSlowCache3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                                   GpuColumnContextCell columnContext,
                                                                   GpuGeologicalStackRecipe recipe,
                                                                   StratigraphicWarpSample warpSample,
                                                                   float bandACarvingEnvelope) {
    DifferentialErosionSlowCache cache;
    cache.active = false;
    cache.gullyWindMultiplier = 1.0;
    cache.fluteNoise = 0.65;
    const float columnarAttenuation = 1.0 - smoothstep(0.15, 0.55, saturate(recipe.pass4ColumnarCooling.x));
    const float carvingGate = saturate(columnContext.gatesAndExposure.y) * saturate(columnContext.gatesAndExposure.z) *
                              bandACarvingEnvelope * columnarAttenuation;
    if (carvingGate <= 1.0e-4) {
        return cache;
    }
    cache.active = true;
    const float2 windVector = columnContext.axesChartVectors.zw;
    const float windStrength = saturate(length(windVector) * max(recipe.pass1Anisotropy.w, 0.0));
    const float gullyScale = max(recipe.pass3OverhangAndArch.y, 2.0);
    const float gullyVariation =
        0.65 + 0.35 * evaluateExactWorldLockedNoiseSigned(grid, warpSample.warpedChartPointMeters, gullyScale, 0xA19273u);
    const float windBoost = lerp(
        1.0,
        0.75 + 0.25 * (0.5 + 0.5 * evaluateExactWorldLockedNoiseSigned(grid, warpSample.warpedChartPointMeters,
                                                                       gullyScale * 0.55, 0xB2A384u)),
        windStrength);
    cache.gullyWindMultiplier = gullyVariation * windBoost;
    if (max(recipe.pass3ArchAndPrecipitate.z, 0.0) > 1.0e-3) {
        cache.fluteNoise =
            0.65 + 0.35 * evaluateExactWorldLockedNoiseSigned(grid, chartPointMeters, 2.8, 0xC3B495u);
    }
    return cache;
}

float evaluateDifferentialErosionDistanceFromSlowCache3D(float3 chartPointMeters, float baseSignedDistanceMeters,
                                                         GpuColumnContextCell columnContext,
                                                         GpuGeologicalStackRecipe recipe,
                                                         StratigraphicHorizonSample horizonSample,
                                                         float bandACarvingEnvelope,
                                                         DifferentialErosionSlowCache slowCache) {
    if (!slowCache.active) {
        return baseSignedDistanceMeters;
    }
    const float columnarAttenuation = 1.0 - smoothstep(0.15, 0.55, saturate(recipe.pass4ColumnarCooling.x));
    const float carvingGate = saturate(columnContext.gatesAndExposure.y) * saturate(columnContext.gatesAndExposure.z) *
                              bandACarvingEnvelope * columnarAttenuation;
    const float overhangEnvelope = max(recipe.pass3OverhangAndArch.x, 1.0);
    const float verticalEnvelope =
        1.0 - smoothstep(overhangEnvelope * 0.60, overhangEnvelope * 1.35, abs(baseSignedDistanceMeters));
    if (verticalEnvelope <= 1.0e-4) {
        return baseSignedDistanceMeters;
    }
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    const float cliffWallGate = smoothstep(0.28, 1.05, slopeGradient);
    const float exposureGain = lerp(0.45, 1.0, saturate(columnContext.gatesAndExposure.w));
    const float steepSlopeAttenuation = min(1.0, 1.55 * rsqrt(1.0 + slopeGradient * slopeGradient));
    const float safeSubStrataScaleMeters = max(recipe.pass2Horizons.w, 2.2);
    const float boundedRecessCapacityMeters =
        min(min(max(recipe.pass2And3Carving.z, 0.0), 0.17 * safeSubStrataScaleMeters), 0.70);
    const float boundedProtrusionCapacityMeters =
        min(min(max(recipe.pass2And3Carving.w, 0.0), 0.10 * safeSubStrataScaleMeters), 0.44);
    const float softBedFactor = 1.0 - smoothstep(0.08, 0.62, horizonSample.hardness);
    const float hardBedFactor = smoothstep(0.42, 0.94, horizonSample.hardness);
    const float commonGain = cliffWallGate * exposureGain * slowCache.gullyWindMultiplier * steepSlopeAttenuation;
    const float recessDepthMeters = boundedRecessCapacityMeters * softBedFactor * commonGain;
    const float protrusionMeters = boundedProtrusionCapacityMeters * hardBedFactor * commonGain;
    float precipitateLipMeters = 0.0;
    const float maximumLipOverhang = max(recipe.pass3ArchAndPrecipitate.z, 0.0);
    if (maximumLipOverhang > 1.0e-3) {
        precipitateLipMeters =
            maximumLipOverhang * exp(-baseSignedDistanceMeters * baseSignedDistanceMeters * 1.45) *
            slowCache.fluteNoise * cliffWallGate * steepSlopeAttenuation;
    }
    return baseSignedDistanceMeters +
           (recessDepthMeters - protrusionMeters - precipitateLipMeters) * carvingGate * verticalEnvelope;
}
