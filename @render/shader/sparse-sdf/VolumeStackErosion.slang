// VolumeStack Pass 3: Differential 3D overhang erosion (soft-bed recess, hard-ledge caprock protrusion, wind/fabric
// anisotropy, precipitate rim lips) and stress-locked 3D basal arch/window aperture carving beneath competent lintels.
#pragma once

#include "sparse-sdf/VolumeStackHorizons.slang"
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
                                                        float bandACarvingEnvelope) {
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
    const float cliffWallGate = smoothstep(0.24, 0.72, slopeGradient);
    const float exposureGain = lerp(0.45, 1.0, saturate(columnContext.gatesAndExposure.w));

    // Wind & fabric directional erosion modulation (stronger undercuts on exposed flanks).
    const float2 windVector = columnContext.axesChartVectors.zw;
    const float windStrength = saturate(length(windVector) * max(recipe.pass1Anisotropy.w, 0.0));
    const float gullyScale = max(recipe.pass3OverhangAndArch.y, 2.0);
    const float gullyVariation =
        0.65 + 0.35 * evaluateWorldLockedNoiseSigned(grid, warpSample.warpedChartPointMeters, gullyScale, 0xA19273u);
    const float windBoost = 1.0 + 0.35 * windStrength *
        (0.5 + 0.5 * evaluateWorldLockedNoiseSigned(grid, warpSample.warpedChartPointMeters, gullyScale * 0.55, 0xB2A384u));

    // Soft-bed inward undercut recess vs. hard-bed outward caprock protrusion.
    const float softBedFactor = 1.0 - smoothstep(0.24, 0.52, horizonSample.hardness);
    const float hardBedFactor = smoothstep(0.58, 0.84, horizonSample.hardness);
    const float recessDepthMeters =
        max(recipe.pass2And3Carving.z, 0.0) * softBedFactor * cliffWallGate * exposureGain * gullyVariation * windBoost;
    const float protrusionMeters =
        max(recipe.pass2And3Carving.w, 0.0) * hardBedFactor * cliffWallGate * exposureGain * gullyVariation;

    // Precipitate terrace lip overhang (mineral rim curtains over active cascade ledges).
    float precipitateLipMeters = 0.0;
    const float maximumLipOverhang = max(recipe.pass3ArchAndPrecipitate.z, 0.0);
    if (maximumLipOverhang > 1.0e-3) {
        const float heightOffset = chartPointMeters.y - columnContext.elevationAndWater.x;
        const float lipBand = exp(-heightOffset * heightOffset * 1.45);
        const float fluteNoise =
            0.65 + 0.35 * evaluateWorldLockedNoiseSigned(grid, chartPointMeters, 2.8, 0xC3B495u);
        precipitateLipMeters = maximumLipOverhang * lipBand * fluteNoise * cliffWallGate;
    }

    float sculptedDistance = baseSignedDistanceMeters +
                             (recessDepthMeters - protrusionMeters - precipitateLipMeters) * carvingGate *
                                 verticalEnvelope;
    result.undercutRecessWeight =
        saturate(recessDepthMeters / max(recipe.pass2And3Carving.z, 0.5)) * cliffWallGate * bandACarvingEnvelope;
    result.ledgeProtrusionWeight = saturate((protrusionMeters + precipitateLipMeters) /
                                            max(recipe.pass2And3Carving.w + maximumLipOverhang, 0.5)) *
                                   cliffWallGate * bandACarvingEnvelope;

    // Stress-locked 3D basal arch / rock window aperture carved strictly beneath competent caprock lintels.
    const float archHeightMeters = recipe.pass3OverhangAndArch.z;
    const float archSpanMeters = recipe.pass3OverhangAndArch.w;
    const float archCellSpacing = recipe.pass3ArchAndPrecipitate.x;
    const float archFloorClearance = recipe.pass3ArchAndPrecipitate.y;
    if (archHeightMeters > 0.5 && archSpanMeters > 0.5 && archCellSpacing > 2.0 && cliffWallGate > 0.25) {
        int3 archCell;
        float3 archFraction;
        computeWorldLockedLatticeCoordinates(grid, float3(chartPointMeters.x, 0.0, chartPointMeters.z),
                                             archCellSpacing, archCell, archFraction);
        const uint archSeed = uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ 0x41524348u;
        const float cellPresence = hashLatticeCornerSigned(int3(archCell.x, 0, archCell.z), archSeed);
        if (cellPresence > 0.12) {
            const float2 cellJitter = float2(
                hashLatticeCornerSigned(int3(archCell.x, 1, archCell.z), archSeed) * 0.16,
                hashLatticeCornerSigned(int3(archCell.x, 2, archCell.z), archSeed) * 0.16);
            const float2 localOffsetMeters = (archFraction.xz - float2(0.5, 0.5) - cellJitter) * archCellSpacing;
            const float strikeDistance = abs(dot(localOffsetMeters, warpSample.strikeChartUnit.xz));
            const float dipDistance = abs(dot(localOffsetMeters, warpSample.dipChartUnit.xz));
            const float archFloorMeters = columnContext.elevationAndWater.y + archFloorClearance;
            const float heightInArch = chartPointMeters.y - archFloorMeters;
            const float halfSpan = max(archSpanMeters * 0.5, 0.5);
            const float halfHeight = max(archHeightMeters * 0.5, 0.5);
            // Smooth parabolic arch opening running along dip axis through thin wall fins/buttresses.
            const float normalizedX = strikeDistance / halfSpan;
            const float normalizedY = (heightInArch - halfHeight * 0.85) / halfHeight;
            const float archCrossSection = (sqrt(normalizedX * normalizedX + normalizedY * normalizedY) - 1.0) *
                                           min(halfSpan, halfHeight);
            const float floorCut = -(heightInArch);
            const float tunnelLength = max(archSpanMeters * 1.45, 4.0);
            const float tunnelDepthCut = dipDistance - tunnelLength;
            const float apertureSdf = max(max(archCrossSection, floorCut), tunnelDepthCut);
            // Only open window where the rock wall is below the caprock lintel top.
            const float lintelSafety =
                smoothstep(1.2, 3.8, (columnContext.elevationAndWater.x - 1.5) - (archFloorMeters + archHeightMeters));
            const float effectiveArchWeight = lintelSafety * carvingGate * cliffWallGate;
            if (effectiveArchWeight > 0.05) {
                const float carvedWithArch =
                    polynomialSmoothMax(sculptedDistance, -apertureSdf * effectiveArchWeight, 0.55);
                if (carvedWithArch > sculptedDistance + 0.02) {
                    result.archWallWeight = saturate((carvedWithArch - sculptedDistance) * 0.85);
                }
                sculptedDistance = carvedWithArch;
            }
        }
    }

    result.signedDistanceMeters = sculptedDistance;
    return result;
}
