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
    // Base Euclidean cliff distance already scales perpendicular to sheer walls (|grad d_base| <= 1.08), so outward
    // caprock ledges keep full Euclidean projection while inward undercut recesses attenuate strictly on narrow
    // symmetric convex crowns (smoothedSlopeGateProfile.w) to prevent spire pinch-off without flattening chasm walls.
    const float narrowCrownCarvingGuard =
        smoothedSlopeGateProfile.x >= 0.0 ? smoothedSlopeGateProfile.w : 1.0;
    const float safeSubStrataScaleMeters = max(recipe.pass2Horizons.w, 2.2);
    const float boundedRecessCapacityMeters =
        min(min(max(recipe.pass2And3Carving.z, 0.0), 0.20 * safeSubStrataScaleMeters), 0.56);
    const float boundedProtrusionCapacityMeters =
        min(min(max(recipe.pass2And3Carving.w, 0.0), 0.15 * safeSubStrataScaleMeters), 0.44);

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
        const float commonGain = exposureGain * gullyVariation * windBoost;
        recessDepthMeters = rawRecessAmplitude * commonGain * narrowCrownCarvingGuard;
        protrusionMeters = rawProtrusionAmplitude * commonGain * narrowCrownCarvingGuard;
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
            precipitateLipMeters = maximumLipOverhang * lipBand * fluteNoise * cliffWallGate;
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
        computeExactWorldLockedLatticeCoordinates(grid, chartPointMeters, archCellSpacing, archCell, archFraction);
        const uint archSeed = uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^
                              asuint(grid.anchorWorldFractionAndSeedHigh.w) ^ 0x41524348u;
        const float cellPresence = hashLatticeCornerSigned(archCell, archSeed);
        if (cellPresence > 0.56) {
            const float3 cellJitter3D = float3(
                hashLatticeCornerSigned(archCell + int3(11, 0, 0), archSeed) * 0.06,
                hashLatticeCornerSigned(archCell + int3(0, 17, 0), archSeed) * 0.06,
                hashLatticeCornerSigned(archCell + int3(0, 0, 23), archSeed) * 0.06);
            const float3 localOffsetWorldMeters =
                (archFraction - float3(0.5, 0.5, 0.5) - cellJitter3D) * archCellSpacing;
            // Strictly zero on all 6 ECEF cube faces (0.43 + 0.06 < 0.50) and projected orthogonally into chart space
            // so basal alcoves remain isotropic and seam-free at all latitudes and longitudes.
            const float cellBoundaryFade =
                1.0 - smoothstep(0.28 * archCellSpacing, 0.43 * archCellSpacing, length(localOffsetWorldMeters));
            const float3 localOffsetChartMeters = projectWorldGradientToChartSpace(grid, localOffsetWorldMeters);
            const float strikeDistance = abs(dot(localOffsetChartMeters.xz, warpSample.strikeChartUnit.xz));
            const float dipDistance = abs(dot(localOffsetChartMeters.xz, warpSample.dipChartUnit.xz));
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
            const float alcoveProfile =
                (1.0 - smoothstep(0.0, 1.0, radialDistance)) * floorWeight * dipEnvelope * cellBoundaryFade;
            const float lintelSafety = smoothstep(
                8.0, 18.0, (columnContext.elevationAndWater.x - 4.0) - (archFloorMeters + archHeightMeters));
            const float alcoveDepthMeters = min(halfSpan * 0.28, 0.95) * alcoveProfile * lintelSafety * carvingGate *
                                            smoothAlcoveCliffGate * verticalEnvelope * narrowCrownCarvingGuard;
            if (alcoveDepthMeters > 1.0e-4) {
                sculptedDistance += alcoveDepthMeters;
                result.archWallWeight = saturate(alcoveDepthMeters * 1.15);
            }
        }
    }

    result.signedDistanceMeters = sculptedDistance;
    return result;
}
