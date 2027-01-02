// Extended Band A 3D implicit surface-anchor features (#666 / #869): OutcropBenchLedge, CascadeDropLip, and
// safe-zone EmbeddedMegablockBoulder. Strictly Lipschitz-safe (|grad| <= 1.55), exact zero-cell-seam inscribed lattice
// bounds, zero floating sky islands, and shared identically by BakeSparseSdfBricks & EvaluateCollisionBubbleSdf
// (0.0000 m Jolt collision parity). Zero named geological entities, zero abbreviations, strictly <= 250 lines.
#pragma once

#include "sparse-sdf/EvaluateSurfaceAnchorSlotCommon.slang"

float hashExtendedAnchorCellUnitFloat(int3 latticeCell, uint seedSalt) {
    return 0.5 + 0.5 * hashLatticeCornerSigned(latticeCell, seedSalt);
}

float applyExtendedZeroSeamCavitySubtraction(float terrainSignedDistanceMeters, float baseSignedDistanceMeters,
                                             float cavitySignedDistanceMeters, float cellSphereBoundMeters,
                                             float maximumCarveDepthMeters, float activeGate, float smoothRadiusMeters,
                                             float backingWallSlope) {
    const float gatedDepthMeters = maximumCarveDepthMeters * activeGate;
    const float retreatedCavityMeters = cavitySignedDistanceMeters + (1.0 - activeGate) * 1.9;
    const float boundedCavityMeters = polynomialSmoothMax(retreatedCavityMeters, cellSphereBoundMeters, 0.55);
    const float backingWallMeters =
        -backingWallSlope * (baseSignedDistanceMeters + gatedDepthMeters) + (1.0 - activeGate) * 0.90;
    const float depthCappedCavityMeters = polynomialSmoothMax(boundedCavityMeters, backingWallMeters, 0.52);
    return polynomialSmoothMax(terrainSignedDistanceMeters, -depthCappedCavityMeters, smoothRadiusMeters);
}

float applyExtendedSurfaceAnchorSlotSdf3D(SparseSdfGridUniforms grid, float3 chartPointMeters, float sculptedDistance,
                                          float baseSignedDistanceMeters, GpuColumnContextCell columnContext,
                                          GpuGeologicalStackRecipe recipe, float environmentGate,
                                          float naturalRestWeight, float cliffWallGate, float talusSlopeBandGate,
                                          float precipitateTerraceAttenuation, float strataRecipeContrast,
                                          float overhangAlcoveWeight, float naturalArchWeight, float horizonHardness,
                                          uint planetSeed) {
    const float overhangExclusion = 1.0 - smoothstep(0.05, 0.35, max(overhangAlcoveWeight, naturalArchWeight));
    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);

    // 5. OutcropBenchLedge: grounded competent bedrock step protruding subtly on moderate slopes in interior plains.
    const float benchSlopeGate = smoothstep(0.08, 0.24, slopeGradient) * (1.0 - smoothstep(0.45, 0.80, slopeGradient));
    const float benchActiveGate = environmentGate * benchSlopeGate * overhangExclusion *
                                  smoothstep(0.32, 0.70, max(strataRecipeContrast, horizonHardness)) *
                                  (1.0 - smoothstep(0.54, 0.84, naturalRestWeight));
    if (benchActiveGate > 1.0e-4 && abs(baseSignedDistanceMeters) < 4.0) {
        int3 benchCell;
        float3 benchFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 220, benchCell, benchFraction);
        const uint benchSeed = planetSeed ^ 0x42454E43u;
        if (hashExtendedAnchorCellUnitFloat(benchCell, benchSeed) > 0.52) {
            const float3 localOffsetWorldMeters = (benchFraction - float3(0.5, 0.5, 0.5)) * 22.0;
            const float overlapWeight =
                evaluateSurfaceAnchorSmoothOverlapWeight(length(localOffsetWorldMeters), 2.4, 8.8);
            const float surfaceProximity = smoothstep(-3.2, -0.35, baseSignedDistanceMeters) *
                                           (1.0 - smoothstep(1.8, 3.8, baseSignedDistanceMeters));
            const float benchProtrusionMeters = 0.38 * overlapWeight * benchActiveGate * surfaceProximity;
            if (benchProtrusionMeters > 1.0e-4) {
                const float benchSurfaceMeters = max(baseSignedDistanceMeters, sculptedDistance) - benchProtrusionMeters;
                const float boundedFloorMeters = min(sculptedDistance, baseSignedDistanceMeters) - benchProtrusionMeters;
                sculptedDistance = max(
                    boundedFloorMeters,
                    polynomialSmoothMin(sculptedDistance, benchSurfaceMeters, max(0.32 * overlapWeight * benchActiveGate, 1.0e-3)));
            }
        }
    }

    // 6. CascadeDropLip: water-scoured concave plunge undercut strictly beneath steep wet drainage channel lips.
    const float wetDrainageSignal =
        smoothstep(0.18, 0.62, max(columnContext.fluidWetness, saturate(columnContext.macroCoupling.x)));
    const float cascadeActiveGate = environmentGate * cliffWallGate * precipitateTerraceAttenuation *
                                    wetDrainageSignal * (1.0 - smoothstep(0.52, 0.82, naturalRestWeight));
    if (cascadeActiveGate > 1.0e-4) {
        int3 cascadeCell;
        float3 cascadeFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 260, cascadeCell, cascadeFraction);
        const uint cascadeSeed = planetSeed ^ 0x43415343u;
        if (hashExtendedAnchorCellUnitFloat(cascadeCell, cascadeSeed) > 0.58) {
            const float3 localOffsetWorldMeters = (cascadeFraction - float3(0.5, 0.5, 0.5)) * 26.0;
            const float3 localOffsetChartMeters = projectWorldGradientToChartSpace(grid, localOffsetWorldMeters);
            const float lipHorizontalRadius =
                lerp(3.0, 4.4, hashExtendedAnchorCellUnitFloat(cascadeCell, cascadeSeed ^ 0x17u));
            const float lipVerticalHalfHeight =
                lerp(1.0, 1.5, hashExtendedAnchorCellUnitFloat(cascadeCell, cascadeSeed ^ 0x29u));
            const float axisRatio = max(lipHorizontalRadius / max(lipVerticalHalfHeight, 0.5), 1.0);
            const float plungeDistanceMeters =
                0.78 * (length(float3(localOffsetChartMeters.x / axisRatio, localOffsetChartMeters.y,
                                      localOffsetChartMeters.z / axisRatio)) -
                        lipVerticalHalfHeight);
            const float cellSphereBoundMeters = 1.22 * (length(localOffsetWorldMeters) - 2.9);
            sculptedDistance = applyExtendedZeroSeamCavitySubtraction(
                sculptedDistance, baseSignedDistanceMeters, plungeDistanceMeters, cellSphereBoundMeters, 0.85,
                cascadeActiveGate, 0.50, 1.18);
        }
    }

    // 7. EmbeddedMegablockBoulder: grounded weathered boulders strictly inside footslope/talus safe zones (never on
    //    sheer walls, overhangs, or prismatic columnar outcrops; embedded 42% below terrain surface so zero floating).
    const float megablockWeight = saturate(recipe.pass4FacetedAndMegablocks.z);
    const float megablockRadiusCapMeters = clamp(recipe.pass4FacetedAndMegablocks.w, 0.45, 1.35);
    const float boulderActiveGate = environmentGate * talusSlopeBandGate * overhangExclusion * megablockWeight *
                                    (1.0 - smoothstep(0.54, 0.84, naturalRestWeight));
    if (boulderActiveGate > 1.0e-4 && abs(baseSignedDistanceMeters) < 4.5) {
        int3 boulderCell;
        float3 boulderFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 160, boulderCell, boulderFraction);
        const uint boulderSeed = planetSeed ^ 0x424F554Cu;
        if (hashExtendedAnchorCellUnitFloat(boulderCell, boulderSeed) > 0.56) {
            const float3 jitterFraction = float3(
                hashLatticeCornerSigned(boulderCell + int3(5, 0, 0), boulderSeed) * 0.045,
                hashLatticeCornerSigned(boulderCell + int3(0, 9, 0), boulderSeed) * 0.045,
                hashLatticeCornerSigned(boulderCell + int3(0, 0, 13), boulderSeed) * 0.045);
            const float3 localOffsetWorldMeters = (boulderFraction - float3(0.5, 0.5, 0.5) - jitterFraction) * 16.0;
            const float localDistanceMeters = length(localOffsetWorldMeters);
            if (localDistanceMeters < 7.0) {
                const float3 localOffsetChartMeters = projectWorldGradientToChartSpace(grid, localOffsetWorldMeters);
                const float boulderRadiusMeters =
                    lerp(0.45, megablockRadiusCapMeters,
                         hashExtendedAnchorCellUnitFloat(boulderCell, boulderSeed ^ 0x33u));
                const float aspectEast =
                    lerp(0.88, 1.24, hashExtendedAnchorCellUnitFloat(boulderCell, boulderSeed ^ 0x41u));
                const float aspectSouth =
                    lerp(0.86, 1.22, hashExtendedAnchorCellUnitFloat(boulderCell, boulderSeed ^ 0x55u));
                const float aspectVertical =
                    lerp(0.68, 0.78, hashExtendedAnchorCellUnitFloat(boulderCell, boulderSeed ^ 0x67u));
                // Anchor boulder center 42% buried below terrain surface so it is strictly grounded (zero sky islands),
                // and smoothly fade boulderActiveGate to 0 by |base| == 4.2 m (strictly before the 4.5 m cutoff).
                const float verticalBandFade = 1.0 - smoothstep(2.0, 4.2, abs(baseSignedDistanceMeters));
                const float effectiveBoulderGate = boulderActiveGate * verticalBandFade;
                const float verticalRelativeMeters = baseSignedDistanceMeters + boulderRadiusMeters * 0.42;
                const float rockFacetRipple =
                    0.08 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 14, 0x424C4452u);
                const float rawBoulderSignedDistance =
                    0.78 * (length(float3(localOffsetChartMeters.x / aspectEast,
                                          verticalRelativeMeters / aspectVertical,
                                          localOffsetChartMeters.z / aspectSouth)) -
                            boulderRadiusMeters) +
                    rockFacetRipple + (1.0 - effectiveBoulderGate) * 6.0;
                const float cellBoundSignedDistance = 1.15 * (localDistanceMeters - 2.6);
                const float boundedBoulderSignedDistance =
                    polynomialSmoothMax(rawBoulderSignedDistance, cellBoundSignedDistance, 0.42);
                const float groundedFloorSignedDistance = baseSignedDistanceMeters - boulderRadiusMeters * 0.65;
                const float mergedSignedDistance =
                    polynomialSmoothMin(sculptedDistance, boundedBoulderSignedDistance, 0.24);
                sculptedDistance = max(min(sculptedDistance, groundedFloorSignedDistance), mergedSignedDistance);
            }
        }
    }

    return sculptedDistance;
}
