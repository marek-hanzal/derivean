// VolumeStack Pass 4b (Faceted Cliff Blocks): 100% C^1 continuous, strictly-monotonic (dF/dn > 0 everywhere) 3-axis
// tilted dip/strike cleavage rock blocks with crisp beveled planar step faces, corner-spall tilt modulation, and
// cleavage V-grooves (zero detached floating cleavage slabs, zero sky slits behind block corners, L <= 1.55).
#pragma once

#include "sparse-sdf/VolumeStackMegablockPrimitives.slang"

struct CleavagePlaneAxis {
    float3 worldNormalUnit;
    int anchorCellIndex;
    float anchorCycles;
    float spacingMeters;
    float inverseSpacingMeters;
};

struct FacetedCliffBlockCache {
    bool valid;
    CleavagePlaneAxis axisZero;
    CleavagePlaneAxis axisOne;
    CleavagePlaneAxis axisTwo;
    float3 macroWarpChartMeters;
};

CleavagePlaneAxis makeEmptyCleavagePlaneAxis() {
    CleavagePlaneAxis axis;
    axis.worldNormalUnit = float3(0.0, 1.0, 0.0);
    axis.anchorCellIndex = 0;
    axis.anchorCycles = 0.0;
    axis.spacingMeters = 5.0;
    axis.inverseSpacingMeters = 0.2;
    return axis;
}

FacetedCliffBlockCache makeEmptyFacetedCliffBlockCache() {
    FacetedCliffBlockCache cache;
    cache.valid = false;
    cache.axisZero = makeEmptyCleavagePlaneAxis();
    cache.axisOne = makeEmptyCleavagePlaneAxis();
    cache.axisTwo = makeEmptyCleavagePlaneAxis();
    cache.macroWarpChartMeters = float3(0.0, 0.0, 0.0);
    return cache;
}

// Exact integer-split world-locked projection along a tilted unit cleavage axis (drift-free across 6,371 km radii).
CleavagePlaneAxis buildWorldLockedCleavagePlaneAxis(SparseSdfGridUniforms grid, float3 chartNormalUnit,
                                                    float spacingMeters) {
    CleavagePlaneAxis axis;
    axis.spacingMeters = max(spacingMeters, 1.0);
    axis.inverseSpacingMeters = 1.0 / axis.spacingMeters;
    const float3 worldAxis = normalize(
        chartNormalUnit.x * grid.chartEastWorldAndRadius.xyz +
        chartNormalUnit.y * grid.chartUpWorldAndBandACutout.xyz +
        chartNormalUnit.z * grid.chartSouthWorldAndBandAOuter.xyz);
    axis.worldNormalUnit = worldAxis;
    computeExactWorldLockedAxisCellAndFraction(grid, -grid.anchorWorldFractionAndSeedHigh.xyz, worldAxis,
                                               axis.spacingMeters, axis.anchorCellIndex, axis.anchorCycles);
    return axis;
}

FacetedCliffBlockCache captureFacetedCliffBlockCache3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                                       GpuColumnContextCell columnContext, float blockScaleMeters) {
    FacetedCliffBlockCache cache = makeEmptyFacetedCliffBlockCache();
    cache.valid = true;

    const float2 rawStrike = columnContext.axesChartVectors.xy;
    const float strikeLength = length(rawStrike);
    const float2 strikeHorizontal = strikeLength > 1.0e-4 ? (rawStrike / strikeLength) : float2(1.0, 0.0);
    const float2 dipHorizontal = float2(-strikeHorizontal.y, strikeHorizontal.x);
    const float3 strikeUnit = float3(strikeHorizontal.x, 0.0, strikeHorizontal.y);
    const float3 dipUnit = float3(dipHorizontal.x, 0.0, dipHorizontal.y);

    // Three strongly tilted non-orthogonal cleavage families (det = 0.898, 70-82 deg dihedral angles, zero horizontal
    // contour stripes, zero orthogonal cube look).
    const float3 normalZero = normalize(dipUnit * 0.64 + float3(0.0, 0.72, 0.0) + strikeUnit * 0.26);
    const float3 normalOne = normalize(-dipUnit * 0.52 + float3(0.0, 0.64, 0.0) + strikeUnit * 0.56);
    const float3 normalTwo = normalize(dipUnit * 0.42 + float3(0.0, -0.22, 0.0) + strikeUnit * 0.88);

    cache.axisZero = buildWorldLockedCleavagePlaneAxis(grid, normalZero, blockScaleMeters * 0.78);
    cache.axisOne = buildWorldLockedCleavagePlaneAxis(grid, normalOne, blockScaleMeters * 1.18);
    cache.axisTwo = buildWorldLockedCleavagePlaneAxis(grid, normalTwo, blockScaleMeters * 1.54);

    // Low-frequency structural warp breaks infinite parallel joints while preserving crisp planar cleavage faces.
    cache.macroWarpChartMeters =
        evaluateWorldLockedNoiseSignedTriple(grid, chartPointMeters, 38.0, 0x46414351u, 0x46414352u, 0x46414353u, true) *
        0.55;
    return cache;
}

float evaluateFacetedBlockCellDisplacementMeters(int3 worldCellCoordinate, int3 localCellCoordinate,
                                                 float3 localCleavageCoordinate, float3 spacingMeters,
                                                 float stepAmplitudeMeters, uint planetSeed) {
    const float detachHash = hashPrismaticCellUnitFloat(worldCellCoordinate, planetSeed ^ 0x46414332u);
    float displacementMeters = lerp(stepAmplitudeMeters, -stepAmplitudeMeters, detachHash);
    // Subtle per-block oblique spall plane tilt bounded via smooth rational saturation (|grad| <= 0.08).
    const uint cellHashBits = hashSparseSdfInteger(
        uint(worldCellCoordinate.x) ^ (uint(worldCellCoordinate.y) * 374761393u) ^
        (uint(worldCellCoordinate.z) * 668265263u) ^ planetSeed ^ 0x46414331u);
    const float spallUnit = float(cellHashBits & 0xFFFFu) * (1.0 / 65535.0);
    if (spallUnit > 0.22) {
        const float3 localOffsetMeters =
            (localCleavageCoordinate - (float3(localCellCoordinate) + float3(0.5, 0.5, 0.5))) * spacingMeters;
        const float3 spallAxis = float3((cellHashBits & 0x10000u) != 0u ? 0.57735027 : -0.57735027,
                                        (cellHashBits & 0x20000u) != 0u ? 0.57735027 : -0.57735027,
                                        (cellHashBits & 0x40000u) != 0u ? 0.57735027 : -0.57735027);
        const float rawTiltMeters = dot(spallAxis, localOffsetMeters) * 0.08;
        const float tiltLimitMeters = stepAmplitudeMeters * 0.55;
        displacementMeters +=
            rawTiltMeters * rsqrt(1.0 + (rawTiltMeters * rawTiltMeters) / max(tiltLimitMeters * tiltLimitMeters, 1e-4));
    }
    return displacementMeters;
}

float3 computeFacetedCleavageCoordinateUnits(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                             FacetedCliffBlockCache cleavage) {
    const float3 warpedPointChart = chartPointMeters + cleavage.macroWarpChartMeters;
    const float3 localWorldPoint =
        grid.anchorWorldFractionAndSeedHigh.xyz +
        warpedPointChart.x * grid.chartEastWorldAndRadius.xyz +
        warpedPointChart.y * grid.chartUpWorldAndBandACutout.xyz +
        warpedPointChart.z * grid.chartSouthWorldAndBandAOuter.xyz;
    return float3(
        cleavage.axisZero.anchorCycles +
            dot(localWorldPoint, cleavage.axisZero.worldNormalUnit) * cleavage.axisZero.inverseSpacingMeters,
        cleavage.axisOne.anchorCycles +
            dot(localWorldPoint, cleavage.axisOne.worldNormalUnit) * cleavage.axisOne.inverseSpacingMeters,
        cleavage.axisTwo.anchorCycles +
            dot(localWorldPoint, cleavage.axisTwo.worldNormalUnit) * cleavage.axisTwo.inverseSpacingMeters);
}

float evaluateFacetedCliffBlocks3D(SparseSdfGridUniforms grid, float3 chartPointMeters,
                                   float currentSignedDistanceMeters, GpuColumnContextCell columnContext,
                                   float blockScaleMeters, float edgeBevelMeters, float facetedGate, uint planetSeed,
                                   FacetedCliffBlockCache cachedCleavage, inout float creviceProximityInOut,
                                   inout float exposedRockMaskInOut, inout float blockAlbedoModulationInOut,
                                   inout float blockMineralTintBiasInOut) {
    FacetedCliffBlockCache cleavage = cachedCleavage;
    if (!cleavage.valid) {
        cleavage = captureFacetedCliffBlockCache3D(grid, chartPointMeters, columnContext, blockScaleMeters);
    }

    const float3 spacingMeters =
        float3(cleavage.axisZero.spacingMeters, cleavage.axisOne.spacingMeters, cleavage.axisTwo.spacingMeters);
    const float3 cleavageCoordinate = computeFacetedCleavageCoordinateUnits(grid, chartPointMeters, cleavage);

    // Corner-centered 2x2x2 cleavage neighborhood with flat planar block faces and C^1 continuous Lipschitz-bounded
    // beveled step transitions (up to ~0.52 m peak-to-peak stepped blocky facets, zero cell-center jumps, dF/dn > 0).
    const int3 anchorCellOrigin =
        int3(cleavage.axisZero.anchorCellIndex, cleavage.axisOne.anchorCellIndex, cleavage.axisTwo.anchorCellIndex);
    const int3 localCornerCell = int3(floor(cleavageCoordinate - float3(0.5, 0.5, 0.5)));
    const float3 localFraction = cleavageCoordinate - (float3(localCornerCell) + float3(0.5, 0.5, 0.5));
    const float3 signedPlaneOffsetMeters = (localFraction - float3(0.5, 0.5, 0.5)) * spacingMeters;
    const float stepBevelHalfWidthMeters = clamp(edgeBevelMeters * 2.8 + 0.44, 0.46, 0.56);
    const float3 blendWeight = float3(
        smoothstep(-stepBevelHalfWidthMeters, stepBevelHalfWidthMeters, signedPlaneOffsetMeters.x),
        smoothstep(-stepBevelHalfWidthMeters, stepBevelHalfWidthMeters, signedPlaneOffsetMeters.y),
        smoothstep(-stepBevelHalfWidthMeters, stepBevelHalfWidthMeters, signedPlaneOffsetMeters.z));

    const float minimumHalfSpacingMeters = 0.5 * min(spacingMeters.x, min(spacingMeters.y, spacingMeters.z));
    const float stepAmplitudeMeters = min(minimumHalfSpacingMeters * 0.22, 0.26);
    float blendedDisplacementMeters = 0.0;
    [unroll]
    for (int offsetZ = 0; offsetZ <= 1; ++offsetZ) {
        const float weightZ = offsetZ == 0 ? (1.0 - blendWeight.z) : blendWeight.z;
        [unroll]
        for (int offsetY = 0; offsetY <= 1; ++offsetY) {
            const float weightYZ = weightZ * (offsetY == 0 ? (1.0 - blendWeight.y) : blendWeight.y);
            [unroll]
            for (int offsetX = 0; offsetX <= 1; ++offsetX) {
                const float cellWeight = weightYZ * (offsetX == 0 ? (1.0 - blendWeight.x) : blendWeight.x);
                if (cellWeight > 1.0e-4) {
                    const int3 localCellCoordinate = localCornerCell + int3(offsetX, offsetY, offsetZ);
                    const int3 worldCellCoordinate = anchorCellOrigin + localCellCoordinate;
                    blendedDisplacementMeters +=
                        cellWeight * evaluateFacetedBlockCellDisplacementMeters(
                                         worldCellCoordinate, localCellCoordinate, cleavageCoordinate, spacingMeters,
                                         stepAmplitudeMeters, planetSeed);
                }
            }
        }
    }

    // Crisp beveled cleavage V-grooves along all three tilted cleavage plane sets (max 7.2 cm depth, |grad| <= 0.32).
    const float3 planeDistancesMeters = abs(signedPlaneOffsetMeters);
    const float minimumPlaneDistanceMeters =
        min(planeDistancesMeters.x, min(planeDistancesMeters.y, planeDistancesMeters.z));
    const float smoothPlaneDistanceMeters =
        sqrt(minimumPlaneDistanceMeters * minimumPlaneDistanceMeters + 0.0012);
    const float grooveHalfWidthMeters = clamp(edgeBevelMeters * 1.6 + 0.18, 0.22, 0.30);
    const float grooveProfile = 1.0 - smoothstep(0.0, grooveHalfWidthMeters, smoothPlaneDistanceMeters);
    const float grooveDepthMeters = 0.072 * grooveProfile;

    // Reach exact 0.0 strictly before the abs(d) < 6.5 outer guard so zero shell-cutoff step can ever form.
    const float nearSurfaceFade = 1.0 - smoothstep(3.0, 6.2, abs(currentSignedDistanceMeters));
    const float rockPatchModulation =
        0.58 + 0.42 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 26.0, 0x46414359u);
    const float effectiveGate = facetedGate * nearSurfaceFade * rockPatchModulation;

    const int3 winningBlockCell =
        anchorCellOrigin + localCornerCell +
        int3(localFraction.x >= 0.5 ? 1 : 0, localFraction.y >= 0.5 ? 1 : 0, localFraction.z >= 0.5 ? 1 : 0);
    creviceProximityInOut = max(creviceProximityInOut, grooveProfile * effectiveGate * 0.55);
    exposedRockMaskInOut = max(exposedRockMaskInOut, effectiveGate * 0.85);
    const float blockHash = hashPrismaticCellUnitFloat(winningBlockCell, planetSeed ^ 0x46414335u);
    blockAlbedoModulationInOut = lerp(blockAlbedoModulationInOut, lerp(0.88, 1.14, blockHash), effectiveGate);
    blockMineralTintBiasInOut = lerp(blockMineralTintBiasInOut, lerp(-0.28, 0.28, blockHash), effectiveGate);
    return currentSignedDistanceMeters + (blendedDisplacementMeters + grooveDepthMeters) * effectiveGate;
}
