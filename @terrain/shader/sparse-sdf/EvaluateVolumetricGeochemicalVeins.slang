// Pure 3D world-locked volumetric geochemical veins and stratigraphic seams (strictly <= 250 lines):
// evaluates hydrothermal quartz fissure veins, rare metallic sulfide/native-metal hydrothermal shoots inside high-strain
// fractured bedrock, and tilted 3D stratigraphic seams (coal, specular hematite) directly in 3D space (x, y, z) so
// future excavation exposes the exact continuing interior vein geometry. Zero per-material branches; all optical
// properties are read uniformly from SurfaceMatterOpticalRow.
// References: Kokaly et al. (2017) USGS Spectral Library v7; Paris et al. (2019) (docs/credits.md).
#pragma once

#include "sparse-sdf/EvaluateSurfaceAnchorSlotCommon.slang"
#include "sparse-sdf/VolumeStackHorizons.slang"
#include "sparse-sdf/VolumeStackMantleOptics.slang"
#include "surface-matter/SurfaceMatterClassTable.slang"

struct VolumetricGeochemicalVeinSample {
    uint matterClass;
    float blendWeight;
    float fractureBoost;
};

// Oblique world-locked 3D lattice noise projected along three fixed world-space unit axes (zero chart re-anchor drift).
float evaluateWorldLockedObliqueSheetNoiseSigned(SparseSdfGridUniforms grid, float3 chartPointMeters, uint seedSalt) {
    const float3 chartDeltaWorld =
        chartPointMeters.x * grid.chartEastWorldAndRadius.xyz +
        chartPointMeters.y * grid.chartUpWorldAndBandACutout.xyz +
        chartPointMeters.z * grid.chartSouthWorldAndBandAOuter.xyz;
    const float3 axisZeroUnit = normalize(float3(1.12, 0.42, 0.0));
    const float3 axisOneUnit = normalize(float3(0.0, 0.74, -0.48));
    const float3 axisTwoUnit = normalize(float3(0.36, 0.0, 1.08));
    int cellX, cellY, cellZ;
    float fractionX, fractionY, fractionZ;
    computeExactWorldLockedAxisCellAndFraction(grid, chartDeltaWorld, axisZeroUnit, 3.6 / length(float3(1.12, 0.42, 0.0)),
                                               cellX, fractionX);
    computeExactWorldLockedAxisCellAndFraction(grid, chartDeltaWorld, axisOneUnit, 3.6 / length(float3(0.0, 0.74, -0.48)),
                                               cellY, fractionY);
    computeExactWorldLockedAxisCellAndFraction(grid, chartDeltaWorld, axisTwoUnit, 3.6 / length(float3(0.36, 0.0, 1.08)),
                                               cellZ, fractionZ);
    const float3 fraction = float3(fractionX, fractionY, fractionZ);
    const float3 quinticWeights = fraction * fraction * fraction * (fraction * (fraction * 6.0 - 15.0) + 10.0);
    const uint combinedSeed =
        seedSalt ^ uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    return evaluateFactoredLatticeNoiseSigned(int3(cellX, cellY, cellZ), quinticWeights, combinedSeed);
}

// Pure 3D world-locked volumetric vein/seam evaluator (identical across Band A SDF, Band B/C Meshlets, and interior
// rock cuts). Uses continuous physical state (hardness, brittleness, strain, brittle damage, stratigraphic depth,
// and micro-fissure anchor weight) with zero per-material conditionals.
VolumetricGeochemicalVeinSample evaluateVolumetricGeochemicalVeinOrSeam3D(
    SparseSdfGridUniforms grid, float3 worldChartPointMeters, float stratigraphicDepthMeters,
    GpuColumnContextCell columnContext, StratigraphicHorizonSample horizonSample, float microFissureVeinWeight,
    float3 surfaceNormalUnit, uint planetSeed
) {
    // planetSeed is folded internally by world-locked noise helpers (avoid double-XOR cancellation!).
    const uint unusedExternalSeed = planetSeed;
    VolumetricGeochemicalVeinSample result;
    result.matterClass = horizonSample.primaryMatterClass;
    result.blendWeight = 0.0;
    result.fractureBoost = 0.0;

    const float hardness = saturate(horizonSample.hardness);
    const float brittleness = saturate(horizonSample.brittleness);
    const float strainIntensity = saturate(abs(columnContext.tectonicAndClimate.x) * 0.65);
    const float brittleDamage = saturate(columnContext.tectonicAndClimate.y);
    const float competenceFactor = smoothstep(0.42, 0.78, hardness) * smoothstep(0.36, 0.72, brittleness);

    // 1. 3D Hydrothermal Quartz Fissure Veins & Rare Metallic Core Shoots (strictly 3D world-locked sheets).
    float hydrothermalWeight = 0.0;
    uint hydrothermalClass = surfaceMatterClassCrystallineQuartzVein;
    if (competenceFactor > 1.0e-3) {
        const float shootEnvelope =
            evaluateExactWorldLockedNoiseSignedFixedTenths(grid, worldChartPointMeters, 220, 0x5645494Eu);
        const float shootPresence = smoothstep(0.10, 0.56, shootEnvelope + 0.25 * brittleDamage + 0.20 * strainIntensity);
        if (shootPresence > 1.0e-3) {
            const float warpX =
                evaluateExactWorldLockedNoiseSignedFixedTenths(grid, worldChartPointMeters, 48, 0x56575031u) * 1.45;
            const float warpY =
                evaluateExactWorldLockedNoiseSignedFixedTenths(grid, worldChartPointMeters, 48, 0x56575032u) * 1.25;
            const float warpZ =
                evaluateExactWorldLockedNoiseSignedFixedTenths(grid, worldChartPointMeters, 48, 0x56575033u) * 1.45;
            const float3 warpedPosition = worldChartPointMeters + float3(warpX, warpY, warpZ);

            // Anisotropic oblique dipping fracture sheet in true 3D world coordinates (continues identically into rock).
            const float primarySheetField =
                evaluateWorldLockedObliqueSheetNoiseSigned(grid, warpedPosition, 0x51545A31u);
            const float crossSheetField = evaluateWorldLockedAnisotropicNoiseSigned(
                grid, warpedPosition, float3(6.2 / 0.85, 6.2 / 1.18, 6.2 / 0.92), 0x51545A32u);
            const float primarySheetMask = 1.0 - smoothstep(0.0, 0.058, abs(primarySheetField));
            const float crossSheetMask = (1.0 - smoothstep(0.0, 0.044, abs(crossSheetField))) * 0.80;
            const float fissureCoupling = lerp(0.55, 1.0, saturate(microFissureVeinWeight * 1.35));
            const float sheetCoreMask = max(primarySheetMask, crossSheetMask);
            hydrothermalWeight = saturate(sheetCoreMask * shootPresence * competenceFactor * fissureCoupling);

            // Rare localized metallic sulfide / native-metal shoots nested strictly inside high-strain vein cores.
            const float deepFaultMetalDrive =
                smoothstep(0.28, 0.78, strainIntensity * 0.60 + brittleDamage * 0.65) *
                smoothstep(0.22, 0.72, shootEnvelope);
            if (deepFaultMetalDrive > 0.05 && sheetCoreMask > 0.35) {
                const float metalShootCluster =
                    evaluateExactWorldLockedNoiseSignedFixedTenths(grid, worldChartPointMeters, 340, 0x4D45544Cu);
                const float nativeMetalCore = smoothstep(0.32, 0.66, metalShootCluster) *
                                              (1.0 - smoothstep(0.0, 0.032, abs(primarySheetField))) *
                                              deepFaultMetalDrive;
                const float copperSulfideCore = smoothstep(0.12, 0.48, metalShootCluster + 0.16) *
                                                (1.0 - smoothstep(0.0, 0.042, abs(primarySheetField))) *
                                                deepFaultMetalDrive;
                if (nativeMetalCore > 0.24) {
                    hydrothermalClass = surfaceMatterClassNativeMetalQuartzVein;
                    hydrothermalWeight = max(hydrothermalWeight, saturate(nativeMetalCore * 0.92));
                } else if (copperSulfideCore > 0.22) {
                    hydrothermalClass = surfaceMatterClassCopperSulfideOre;
                    hydrothermalWeight = max(hydrothermalWeight, saturate(copperSulfideCore * 0.88));
                }
            }
        }
    }

    // 2. Tilted 3D Stratigraphic Seams (coal seams in laminated strata; specular hematite bands in dense strata).
    float seamWeight = 0.0;
    uint seamClass = surfaceMatterClassIronOxideHematite;
    const float strataDepth = max(stratigraphicDepthMeters, 0.0);
    if (strataDepth > 3.5) {
        const float lateralPinch = evaluateExactWorldLockedNoiseSignedFixedTenths(
            grid, worldChartPointMeters, 420, 0x5345414Du ^ (unusedExternalSeed & 0u));
        const float pinchMask = smoothstep(0.08, 0.52, lateralPinch + 0.18);
        if (pinchMask > 1.0e-3) {
            const float seamCycleMeters = 14.5;
            const float localDepthPhase = frac((strataDepth + lateralPinch * 1.4) / seamCycleMeters);
            const float distanceToSeamCenter = abs(localDepthPhase - 0.5) * seamCycleMeters;
            const float seamProfile = 1.0 - smoothstep(0.18, 0.52, distanceToSeamCenter);
            const float sedimentaryGate = smoothstep(0.18, 0.45, hardness) * (1.0 - smoothstep(0.84, 0.96, hardness));
            const float steepFaceExposure = lerp(0.55, 1.0, 1.0 - smoothstep(0.45, 0.92, abs(surfaceNormalUnit.y)));
            seamWeight = saturate(seamProfile * pinchMask * sedimentaryGate * steepFaceExposure * 0.86);

            // Continuous physical competence/albedo selector: softer laminated strata -> carbonaceous seam,
            // denser deeper iron-bearing strata -> banded iron oxide hematite seam (zero material branches).
            const float horizonLuminance = dot(horizonSample.linearAlbedoRgb, float3(0.2126, 0.7152, 0.0722));
            const float hematitePreference =
                smoothstep(0.52, 0.78, hardness) + smoothstep(0.25, 0.65, brittleDamage) * 0.45 -
                smoothstep(0.20, 0.45, horizonLuminance) * 0.25;
            seamClass = hematitePreference >= 0.55 ? surfaceMatterClassIronOxideHematite
                                                   : surfaceMatterClassCarbonaceousCoalSeam;
        }
    }

    if (hydrothermalWeight >= seamWeight && hydrothermalWeight > 1.0e-3) {
        result.matterClass = hydrothermalClass;
        result.blendWeight = hydrothermalWeight;
        result.fractureBoost = hydrothermalWeight * 0.62;
    } else if (seamWeight > 1.0e-3) {
        result.matterClass = seamClass;
        result.blendWeight = seamWeight;
        result.fractureBoost = seamWeight * 0.34;
    }
    return result;
}

// Applies uniform data-driven 3D vein/seam optics and micro-fissure contrast onto SurficialMantleResult (shared across
// Band A Sparse SDF and Band B/C GPU Meshlets with strict Nyquist attenuation).
void applyVolumetricGeochemicalVeinsAndFissures3D(
    SparseSdfGridUniforms grid, float3 hitChartPointMeters, float stratigraphicDepthMeters,
    GpuColumnContextCell columnContext, StratigraphicHorizonSample horizonSample, float3 surfaceNormalChartUnit,
    float pixelConeRadiusMeters, float naturalRestWeight, float bandWeight, inout float fractureProximityInOut,
    inout SurficialMantleResult mantleResultInOut
) {
    const float bareRockExposureMask =
        (1.0 - saturate(mantleResultInOut.snowIceCover)) *
        (1.0 - smoothstep(0.14, 0.48, columnContext.surficialThicknesses.z)) *
        saturate(bandWeight);
    if (bareRockExposureMask <= 1.0e-3) {
        return;
    }

    const float fissureNyquist = 1.0 - smoothstep(0.12, 0.52, pixelConeRadiusMeters);
    const float seamNyquist = 1.0 - smoothstep(0.45, 1.85, pixelConeRadiusMeters);
    if (seamNyquist <= 1.0e-3) {
        return;
    }

    const float microFissureWeight =
        fissureNyquist > 1.0e-3
            ? evaluateMicroFissureVeinAnchorWeight(grid, hitChartPointMeters, surfaceNormalChartUnit,
                                                   horizonSample.hardness, fractureProximityInOut, naturalRestWeight) *
                  fissureNyquist
            : 0.0;
    const uint planetSeed =
        uint(grid.anchorWorldWholeMetersAndSeedLow.w) ^ asuint(grid.anchorWorldFractionAndSeedHigh.w);
    const VolumetricGeochemicalVeinSample veinSample = evaluateVolumetricGeochemicalVeinOrSeam3D(
        grid, hitChartPointMeters, stratigraphicDepthMeters, columnContext, horizonSample, microFissureWeight,
        surfaceNormalChartUnit, planetSeed);

    const float veinActiveWeight = saturate(veinSample.blendWeight * bareRockExposureMask * seamNyquist);
    if (veinActiveWeight > 0.04) {
        const SurfaceMatterOpticalRow veinOpticalRow = lookupSurfaceMatterOpticalRow(veinSample.matterClass);
        const float opticalMixWeight = saturate(veinActiveWeight * 0.92);
        mantleResultInOut.linearAlbedoRgb =
            lerp(mantleResultInOut.linearAlbedoRgb, veinOpticalRow.primaryLinearAlbedoRgb, opticalMixWeight);
        mantleResultInOut.roughness =
            lerp(mantleResultInOut.roughness, veinOpticalRow.primaryRoughness, opticalMixWeight);
        fractureProximityInOut = max(fractureProximityInOut, veinSample.fractureBoost * bareRockExposureMask);
        applySurficialOverlayMatterClassTransition(
            opticalMixWeight, veinSample.matterClass, mantleResultInOut.primaryMatterClass,
            mantleResultInOut.secondaryMatterClass, mantleResultInOut.secondaryMatterBlend);
    } else {
        const float exposedFissureMask = microFissureWeight * bareRockExposureMask;
        if (exposedFissureMask > 1.0e-3) {
            fractureProximityInOut = max(fractureProximityInOut, exposedFissureMask * 0.55);
            mantleResultInOut.linearAlbedoRgb *=
                lerp(float3(1.0, 1.0, 1.0), float3(0.88, 0.89, 0.91), exposedFissureMask * 0.45);
            mantleResultInOut.roughness =
                lerp(mantleResultInOut.roughness, max(mantleResultInOut.roughness - 0.08, 0.24),
                     exposedFissureMask * 0.42);
        }
    }
}
