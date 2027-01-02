// Paris, Galin, Peytavie, Guerin, & Gain (2019), "Terrain Amplification with Implicit 3D Features", ACM TOG 38(6),
// DOI 10.1145/3342765 (docs/credits.md): Lipschitz-safe (|grad| <= 1.55), zero-cell-seam Band A 3D implicit features
// (OverhangUndercutAlcove, NaturalSpanArch, DissolutionCavityEntrance, TalusApronDeposit) gated by Natural Rest.
// Shared identically by BakeSparseSdfBricks, EvaluateCollisionBubbleSdf (0.0000 m Jolt parity), and Band A resolve.
#pragma once

#include "sparse-sdf/EvaluateSurfaceAnchorSlotCommon.slang"
#include "sparse-sdf/EvaluateSurfaceAnchorSlotExtendedSdf.slang"
#include "sparse-sdf/VolumeStackHorizons.slang"
#include "sparse-sdf/VolumeStackWarp.slang"

struct SurfaceAnchorSlotSdfResult {
    float signedDistanceMeters;
    float overhangAlcoveWeight;
    float naturalArchWeight;
    float dissolutionCavityWeight;
    float talusApronWeight;
    float naturalRestWeight;
};

// Provably Lipschitz-safe (|grad| <= 1.55), bit-for-bit zero-cell-seam CSG cavity subtraction:
// activeGate depends strictly on 48-point smoothedSlopeGateProfile.x (|grad| <= 0.09/m), 42 m Natural Rest
// (|grad| <= 0.05/m), and recipe constants so retreatedCavityMeters and backingWallMeters stay strictly Lipschitz-safe.
float applyBoundedZeroSeamCavitySubtraction(float terrainSignedDistanceMeters, float baseSignedDistanceMeters,
                                            float cavitySignedDistanceMeters, float cellSphereBoundMeters,
                                            float maximumCarveDepthMeters, float activeGate, float smoothRadiusMeters,
                                            float backingWallSlope, out float carveActivityOut) {
    const float gatedDepthMeters = maximumCarveDepthMeters * activeGate;
    const float retreatedCavityMeters = cavitySignedDistanceMeters + (1.0 - activeGate) * 1.9;
    const float boundedCavityMeters = polynomialSmoothMax(retreatedCavityMeters, cellSphereBoundMeters, 0.55);
    const float backingWallMeters =
        -backingWallSlope * (baseSignedDistanceMeters + gatedDepthMeters) + (1.0 - activeGate) * 0.90;
    const float depthCappedCavityMeters = polynomialSmoothMax(boundedCavityMeters, backingWallMeters, 0.52);
    const float carvedSignedDistanceMeters =
        polynomialSmoothMax(terrainSignedDistanceMeters, -depthCappedCavityMeters, smoothRadiusMeters);
    carveActivityOut = saturate((carvedSignedDistanceMeters - terrainSignedDistanceMeters) * 0.85);
    return carvedSignedDistanceMeters;
}

float hashAnchorCellUnitFloat(int3 latticeCell, uint seedSalt) {
    return 0.5 + 0.5 * hashLatticeCornerSigned(latticeCell, seedSalt);
}

SurfaceAnchorSlotSdfResult evaluateSurfaceAnchorSlotSdf3D(
    SparseSdfGridUniforms grid, float3 chartPointMeters, float terrainSignedDistanceMeters,
    float baseSignedDistanceMeters, GpuColumnContextCell columnContext, GpuGeologicalStackRecipe recipe,
    StratigraphicWarpSample warpSample, StratigraphicHorizonSample horizonSample, float bandACarvingEnvelope,
    float4 smoothedSlopeGateProfile = float4(-1.0, 0.0, 0.0, 0.0)) {
    SurfaceAnchorSlotSdfResult result;
    result.signedDistanceMeters = terrainSignedDistanceMeters;
    result.overhangAlcoveWeight = 0.0;
    result.naturalArchWeight = 0.0;
    result.dissolutionCavityWeight = 0.0;
    result.talusApronWeight = 0.0;
    result.naturalRestWeight = 0.0;

    const float stackWeight = saturate(columnContext.gatesAndExposure.z);
    if (stackWeight <= 1.0e-4 || bandACarvingEnvelope <= 1.0e-4 || abs(baseSignedDistanceMeters) > 22.0) {
        return result;
    }

    const float columnarAttenuation = 1.0 - smoothstep(0.15, 0.55, saturate(recipe.pass4ColumnarCooling.x));
    const float iceColdGate = 1.0 - smoothstep(268.0, 278.0, columnContext.tectonicAndClimate.z);
    const float activeIceMask = smoothstep(0.05, 0.55, max(recipe.pass5Cryosphere.y, 0.0)) * iceColdGate;
    const float nonIceGate = 1.0 - smoothstep(0.10, 0.48, activeIceMask);
    const float environmentGate = stackWeight * columnarAttenuation * nonIceGate * bandACarvingEnvelope;
    if (environmentGate <= 1.0e-4) {
        return result;
    }

    const float naturalRestWeight = evaluateSurfaceAnchorNaturalRestWeight(grid, chartPointMeters);
    result.naturalRestWeight = naturalRestWeight;

    const float slopeGradient = max(columnContext.elevationAndWater.w, 0.0);
    // Use 48-point spatially smoothed slope gates directly (|grad| <= 0.09/m; never re-sharpen with narrow smoothsteps).
    const float cliffWallGate =
        smoothedSlopeGateProfile.x >= 0.0 ? smoothedSlopeGateProfile.x : smoothstep(0.28, 1.05, slopeGradient);
    const float talusSlopeBandGate =
        smoothedSlopeGateProfile.x >= 0.0
            ? smoothedSlopeGateProfile.z
            : (smoothstep(0.16, 0.44, slopeGradient) * (1.0 - smoothstep(0.55, 1.15, slopeGradient)));
    const float precipitateTerraceAttenuation =
        1.0 - smoothstep(0.15, 0.35, max(recipe.pass3ArchAndPrecipitate.z, 0.0));
    const float strataRecipeContrast =
        saturate(max(recipe.pass2Horizons.z * 0.85, max(recipe.pass2And3Carving.z * 1.35, 0.0)));

    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    float sculptedDistance = terrainSignedDistanceMeters;

    // 1. OverhangUndercutAlcove (Paris 2019): gravity-aligned horizontal recessed alcove beneath competent caprock.
    const float alcoveActiveGate =
        environmentGate * cliffWallGate * precipitateTerraceAttenuation *
        smoothstep(0.16, 0.52, strataRecipeContrast) * (1.0 - smoothstep(0.55, 0.85, naturalRestWeight));
    if (alcoveActiveGate > 1.0e-4) {
        int3 alcoveCell;
        float3 alcoveFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 280, alcoveCell, alcoveFraction);
        const uint alcoveSeed = planetSeed ^ 0x4F564847u;
        const float presenceRoll = hashAnchorCellUnitFloat(alcoveCell, alcoveSeed);
        if (presenceRoll > 0.36) {
            const float3 jitterFraction = float3(
                hashLatticeCornerSigned(alcoveCell + int3(11, 0, 0), alcoveSeed) * 0.030,
                hashLatticeCornerSigned(alcoveCell + int3(0, 17, 0), alcoveSeed) * 0.030,
                hashLatticeCornerSigned(alcoveCell + int3(0, 0, 23), alcoveSeed) * 0.030);
            const float3 localOffsetWorldMeters = (alcoveFraction - float3(0.5, 0.5, 0.5) - jitterFraction) * 28.0;
            // Orthogonal projection into local chart frame aligns oblate alcoves strictly horizontally with gravity.
            const float3 localOffsetChartMeters = projectWorldGradientToChartSpace(grid, localOffsetWorldMeters);
            const float horizontalRadiusMeters =
                lerp(4.4, 6.0, hashAnchorCellUnitFloat(alcoveCell, alcoveSeed ^ 0x19u));
            const float verticalHalfHeightMeters =
                lerp(1.5, 2.2, hashAnchorCellUnitFloat(alcoveCell, alcoveSeed ^ 0x2Bu));
            const float horizontalAxisRatio = max(horizontalRadiusMeters / max(verticalHalfHeightMeters, 0.5), 1.0);
            const float ellipsoidDistanceMeters =
                length(float3(localOffsetChartMeters.x / horizontalAxisRatio, localOffsetChartMeters.y,
                              localOffsetChartMeters.z / horizontalAxisRatio)) -
                verticalHalfHeightMeters;
            const float rockWallRippleMeters =
                0.15 * evaluateExactWorldLockedNoiseSignedFixedTenths(grid, chartPointMeters, 26, 0x414C4339u);
            const float cavityDistanceMeters = 0.76 * ellipsoidDistanceMeters + rockWallRippleMeters;
            const float cellSphereBoundMeters = 1.24 * (length(localOffsetWorldMeters) - 2.8);
            float alcoveCarveActivity = 0.0;
            sculptedDistance = applyBoundedZeroSeamCavitySubtraction(
                sculptedDistance, baseSignedDistanceMeters, cavityDistanceMeters, cellSphereBoundMeters, 1.85,
                alcoveActiveGate, 0.52, 1.18, alcoveCarveActivity);
            result.overhangAlcoveWeight = alcoveCarveActivity;
        }
    }

    // 2. NaturalSpanArch (Paris 2019): sparse vaulted 3D opening spanning competent exposed spurs beneath thick lintels.
    const float archActiveGate =
        environmentGate * cliffWallGate * cliffWallGate * precipitateTerraceAttenuation *
        smoothstep(0.24, 0.62, strataRecipeContrast) * (1.0 - smoothstep(0.48, 0.78, naturalRestWeight));
    if (archActiveGate > 1.0e-4) {
        int3 archCell;
        float3 archFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 480, archCell, archFraction);
        const uint archSeed = planetSeed ^ 0x41524336u;
        const float archPresenceRoll = hashAnchorCellUnitFloat(archCell, archSeed);
        if (archPresenceRoll > 0.84) {
            const float3 jitterFraction = float3(
                hashLatticeCornerSigned(archCell + int3(7, 0, 0), archSeed) * 0.022,
                hashLatticeCornerSigned(archCell + int3(0, 13, 0), archSeed) * 0.022,
                hashLatticeCornerSigned(archCell + int3(0, 0, 19), archSeed) * 0.022);
            const float3 localOffsetWorldMeters = (archFraction - float3(0.5, 0.5, 0.5) - jitterFraction) * 48.0;
            const float3 localOffsetChartMeters = projectWorldGradientToChartSpace(grid, localOffsetWorldMeters);
            const float2 tunnelAxisXZ =
                length(warpSample.dipChartUnit.xz) > 1.0e-4 ? normalize(warpSample.dipChartUnit.xz) : float2(1.0, 0.0);
            const float2 crossAxisXZ = float2(-tunnelAxisXZ.y, tunnelAxisXZ.x);
            const float alongTunnelMeters = dot(localOffsetChartMeters.xz, tunnelAxisXZ);
            const float acrossSpanMeters = dot(localOffsetChartMeters.xz, crossAxisXZ);
            const float tunnelHalfLengthMeters = lerp(4.0, 5.4, hashAnchorCellUnitFloat(archCell, archSeed ^ 0x3Du));
            const float archRadiusMeters = lerp(1.9, 2.5, hashAnchorCellUnitFloat(archCell, archSeed ^ 0x51u));
            const float clampedAlongMeters = clamp(alongTunnelMeters, -tunnelHalfLengthMeters, tunnelHalfLengthMeters);
            const float3 nearestAxisOffset =
                float3(acrossSpanMeters, localOffsetChartMeters.y, alongTunnelMeters - clampedAlongMeters);
            const float archTunnelDistanceMeters = 0.78 * (length(nearestAxisOffset) - archRadiusMeters);
            const float archCellSphereBoundMeters = 1.22 * (length(localOffsetWorldMeters) - 6.0);
            float archCarveActivity = 0.0;
            sculptedDistance = applyBoundedZeroSeamCavitySubtraction(
                sculptedDistance, baseSignedDistanceMeters, archTunnelDistanceMeters, archCellSphereBoundMeters, 2.65,
                archActiveGate, 0.56, 1.18, archCarveActivity);
            result.naturalArchWeight = archCarveActivity;
        }
    }

    // 3. DissolutionCavityEntrance: smooth organic cliff-base recess driven purely by recipe ductility & slope fields.
    const float recipeSolubleDuctility =
        smoothstep(0.18, 0.60, strataRecipeContrast) * (1.0 - 0.55 * saturate(recipe.pass2And3Carving.y));
    const float dissolutionActiveGate =
        environmentGate * cliffWallGate * precipitateTerraceAttenuation * recipeSolubleDuctility *
        (1.0 - smoothstep(0.56, 0.84, naturalRestWeight));
    if (dissolutionActiveGate > 1.0e-4) {
        int3 cavityCell;
        float3 cavityFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 240, cavityCell, cavityFraction);
        const uint cavitySeed = planetSeed ^ 0x44495353u;
        const float cavityPresenceRoll = hashAnchorCellUnitFloat(cavityCell, cavitySeed);
        if (cavityPresenceRoll > 0.64) {
            const float3 localOffsetWorldMeters = (cavityFraction - float3(0.5, 0.5, 0.5)) * 24.0;
            const float3 localOffsetChartMeters = projectWorldGradientToChartSpace(grid, localOffsetWorldMeters);
            const float domeHorizontalRadius = lerp(2.5, 3.4, hashAnchorCellUnitFloat(cavityCell, cavitySeed ^ 0x11u));
            const float domeVerticalRadius = lerp(1.3, 1.8, hashAnchorCellUnitFloat(cavityCell, cavitySeed ^ 0x22u));
            const float domeAxisRatio = max(domeHorizontalRadius / max(domeVerticalRadius, 0.5), 1.0);
            const float domeDistanceMeters =
                0.78 * (length(float3(localOffsetChartMeters.x / domeAxisRatio, localOffsetChartMeters.y,
                                      localOffsetChartMeters.z / domeAxisRatio)) -
                        domeVerticalRadius);
            const float domeCellSphereBoundMeters = 1.24 * (length(localOffsetWorldMeters) - 2.6);
            float dissolutionActivity = 0.0;
            sculptedDistance = applyBoundedZeroSeamCavitySubtraction(
                sculptedDistance, baseSignedDistanceMeters, domeDistanceMeters, domeCellSphereBoundMeters, 1.55,
                dissolutionActiveGate, 0.48, 1.18, dissolutionActivity);
            result.dissolutionCavityWeight = dissolutionActivity;
        }
    }

    // 4. TalusApronDeposit: gentle colluvial scree lobes smoothly merged onto cliff footslopes via smoothMin.
    const float talusCapacity = smoothstep(0.05, 0.45, max(recipe.pass4And5Talus.w, 0.0));
    const float talusSlotGate =
        environmentGate * talusSlopeBandGate * talusCapacity *
        (1.0 - smoothstep(0.05, 0.40, max(result.overhangAlcoveWeight, result.naturalArchWeight))) *
        (1.0 - smoothstep(0.58, 0.88, naturalRestWeight));
    if (talusSlotGate > 1.0e-4 && abs(baseSignedDistanceMeters) < 4.5) {
        int3 talusCell;
        float3 talusFraction;
        computeExactWorldLockedLatticeCoordinatesFixedTenths(grid, chartPointMeters, 200, talusCell, talusFraction);
        const uint talusSeed = planetSeed ^ 0x54414C55u;
        // Hash full 3D ECEF cell & bound strictly inside the inscribed 10 m radius sphere (< 0.5 * 20 m) so lobes
        // stay isotropic at every latitude and hit exact 0.0 on all 6 cell faces with zero seam jump.
        if (hashAnchorCellUnitFloat(talusCell, talusSeed) > 0.34) {
            const float3 localOffsetWorldMeters = (talusFraction - float3(0.5, 0.5, 0.5)) * 20.0;
            const float overlapWeight =
                evaluateSurfaceAnchorSmoothOverlapWeight(length(localOffsetWorldMeters), 2.6, 8.4);
            const float surfaceProximity = smoothstep(-3.8, -0.4, baseSignedDistanceMeters);
            const float lobeThicknessMeters = 0.42 * overlapWeight * talusSlotGate * surfaceProximity;
            if (lobeThicknessMeters > 1.0e-4) {
                const float apronSdfMeters = max(baseSignedDistanceMeters, sculptedDistance) - lobeThicknessMeters;
                const float filletRadiusMeters = 0.36 * overlapWeight * talusSlotGate;
                // Cap smoothMin fillet overshoot so outward lobe deposit strictly never exceeds lobeThicknessMeters.
                const float boundedDepositFloorMeters = min(sculptedDistance, baseSignedDistanceMeters) - lobeThicknessMeters;
                sculptedDistance = max(
                    boundedDepositFloorMeters,
                    polynomialSmoothMin(sculptedDistance, apronSdfMeters, max(filletRadiusMeters, 1.0e-3)));
                result.talusApronWeight = saturate(overlapWeight * talusSlotGate);
            }
        }
    }

    sculptedDistance = applyExtendedSurfaceAnchorSlotSdf3D(
        grid, chartPointMeters, sculptedDistance, baseSignedDistanceMeters, columnContext, recipe, environmentGate,
        naturalRestWeight, cliffWallGate, talusSlopeBandGate, precipitateTerraceAttenuation, strataRecipeContrast,
        result.overhangAlcoveWeight, result.naturalArchWeight, horizonSample.hardness, planetSeed);

    result.signedDistanceMeters = sculptedDistance;
    return result;
}
