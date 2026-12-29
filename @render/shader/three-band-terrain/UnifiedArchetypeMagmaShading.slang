// Unified single-source-of-truth multi-scale convective molten crust and incandescent upwelling shading shared
// identically across CDLOD, VolumetricTerrain, BreaklineMeshlet, and HorizonEnvelopeRing (0 m..524 km).
// Mirrors CPU InternalMoltenCrustHierarchy.hpp bit-for-bit with continuous Nyquist band-limiting, zero distance-ring
// seams, 3D plate tilt normals, live deterministic drift, and 555 nm Wien photometric mean conservation.
// References: Planck (1901); Hon et al. (1994); Solomatov (2000); Flynn et al. (1993); Spampinato et al. (2008).
#pragma once

#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaConvection.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaHierarchy.slang"

struct UnifiedArchetypeMagmaSurfaceResult {
    float3 linearAlbedoRgb;
    float roughness;
    float3 shadingNormalUnit;
    float emissionTemperatureKelvin;
    float3 riftRimBounceRadianceRgb;
    float activeBlendWeight;
};

UnifiedArchetypeMagmaSurfaceResult evaluateUnifiedArchetypeMagmaShading(
    MagmaCrustShaderUniforms magmaCrustUniforms, float moltenPlateWeight, float bulkTemperatureKelvin,
    float2 chartPositionMeters, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float3 geometricNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float horizontalFootprintMeters
) {
    UnifiedArchetypeMagmaSurfaceResult output;
    output.linearAlbedoRgb = float3(0.088, 0.076, 0.070);
    output.roughness = 0.76;
    output.shadingNormalUnit = geometricNormalUnit;
    output.emissionTemperatureKelvin = bulkTemperatureKelvin;
    output.riftRimBounceRadianceRgb = float3(0.0, 0.0, 0.0);
    output.activeBlendWeight = 0.0;

    const float clampedPlateWeight = saturate(moltenPlateWeight);
    if (magmaCrustUniforms.stateParameters.x <= 0.5 || clampedPlateWeight <= 1.0e-3) {
        return output;
    }

    const float elapsedSeconds = magmaCrustUniforms.stateParameters.y;
    const float solidusKelvin = max(magmaCrustUniforms.stateParameters.z, 800.0);
    const float liquidusKelvin = max(magmaCrustUniforms.stateParameters.w, solidusKelvin + 50.0);
    const float meltoutStartKelvin = magmaCrustUniforms.meltoutBoundsKelvinAndReserved.x;
    const float meltoutCompleteKelvin = max(meltoutStartKelvin + 1.0, magmaCrustUniforms.meltoutBoundsKelvinAndReserved.y);
    const float thermalMeltFraction = smoothstep(solidusKelvin, liquidusKelvin, bulkTemperatureKelvin);
    const float riftOpenness = smoothstep(0.02, 0.75, thermalMeltFraction);
    const float superheatSurvival = 1.0 - smoothstep(meltoutStartKelvin, meltoutCompleteKelvin, bulkTemperatureKelvin);
    const float meltGlowScale = smoothstep(solidusKelvin - 120.0, solidusKelvin + 80.0, bulkTemperatureKelvin);

    const float3 deltaWorldMeters = resolveMagmaDeltaWorldMeters(
        chartPositionMeters, magmaCrustUniforms.anchorSurfaceChartAndRadius, chartEastWorld, chartUpWorld,
        chartSouthWorld);
    const float3 radialUpWorldUnit = normalize(
        radialUpUnit.x * chartEastWorld + radialUpUnit.y * chartUpWorld + radialUpUnit.z * chartSouthWorld);

    const int3 anchorCellBase = magmaCrustUniforms.scales[0].baseCellAndReserved.xyz;
    const float3 anchorFractionBase = magmaCrustUniforms.scales[0].baseFractionAndCellSizeMeters.xyz;
    const uint2 planetSeed = magmaCrustUniforms.scales[0].scaleSeedLowHighAndReserved.xy ^ uint2(0x8897D730u, 0x33BCE3F3u);

    const float clampedFootprint = max(horizontalFootprintMeters, 1.0e-3);
    // Continuous hierarchical Nyquist visibility windows with ZERO abrupt scale-swap ring seams.
    const float shieldVisibility = 1.0 - smoothstep(10.0, 28.0, clampedFootprint);
    const float mediumVisibility = 1.0 - smoothstep(3.8, 11.5, clampedFootprint);
    const float founderVisibility = 1.0 - smoothstep(1.4, 4.8, clampedFootprint);
    const float fineMicroFade = (1.0 - smoothstep(0.20, 1.60, clampedFootprint)) * shieldVisibility;

    const UnifiedMagmaConvectiveRegime regime = evaluateUnifiedMagmaConvectiveRegime(
        anchorCellBase, anchorFractionBase, deltaWorldMeters, radialUpWorldUnit, planetSeed, elapsedSeconds,
        clampedFootprint);

    const float meanSlabTopWienKelvin = evaluateMeanSlabTopWienKelvin(bulkTemperatureKelvin);
    const float activeMeanChannelKelvin = evaluateMeanMoltenChannelWienKelvin(bulkTemperatureKelvin);
    const float meanRiftKelvin = lerp(meanSlabTopWienKelvin, activeMeanChannelKelvin, meltGlowScale);

    // Macro regime photometric target stays coherent from 0 m to 524 km (upwelling pools glow hot, compression zones stay dark).
    const float regimeExposedFraction = saturate(lerp(
        lerp(0.11, 0.42, regime.upwellingIntensity) * riftOpenness + 0.52 * regime.upwellingPoolMask * riftOpenness,
        1.0, 1.0 - superheatSurvival));
    const float macroSlabAge = saturate(0.58 + 0.28 * regime.compressionIntensity - 0.30 * regime.upwellingIntensity);
    const float macroCrustKelvin = evaluatePerSlabTopTemperatureKelvin(macroSlabAge, bulkTemperatureKelvin);
    const float macroChannelKelvin = lerp(
        macroCrustKelvin,
        min(bulkTemperatureKelvin, activeMeanChannelKelvin * lerp(0.95, 1.03, regime.upwellingPoolMask)),
        meltGlowScale);
    const float macroPhotometricKelvin =
        computeUnifiedMagmaWienMeanKelvin(macroCrustKelvin, macroChannelKelvin, regimeExposedFraction);
    const float macroSolidMask = saturate((1.0 - regimeExposedFraction) * superheatSurvival);

    float resolvedTemperatureKelvin = macroPhotometricKelvin;
    float resolvedSolidMask = macroSolidMask;
    float3 resolvedAlbedoRgb = lerp(float3(0.055, 0.042, 0.036), float3(0.088, 0.076, 0.070), resolvedSolidMask);
    float resolvedRoughness = lerp(0.26, 0.78, resolvedSolidMask);
    float3 resolvedNormalUnit = geometricNormalUnit;
    float3 riftRimBounceRadiance = float3(0.0, 0.0, 0.0);

    if (shieldVisibility > 1.0e-3) {
        const float3 domainWarp = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 3, 4, 14.0,
            planetSeed ^ uint2(0x454E5731u, 0x4D4F4C54u));
        const float3 roughnessNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 2, 1, 5.25,
            planetSeed ^ uint2(0x454E5231u, 0x4D4F4C54u));

        const UnifiedMagmaHierarchySample hierarchy = evaluateUnifiedMagmaHierarchy(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, radialUpWorldUnit, regime, domainWarp,
            roughnessNoise, planetSeed, elapsedSeconds, riftOpenness, clampedFootprint, mediumVisibility,
            founderVisibility);

        const float solidMask = saturate(hierarchy.slabElevationFactor * superheatSurvival);
        const float moltenGapMask = saturate(1.0 - solidMask);
        const float gapWaveWeight = moltenGapMask * moltenGapMask;

        const float baseSlabTopKelvin =
            evaluatePerSlabTopTemperatureKelvin(hierarchy.slabAgeUnit, bulkTemperatureKelvin) *
            evaluateSlabCenterConductionScale(hierarchy.primaryInsetMeters, 4.2);

        float3 fineMicroNoise = float3(0.0, 0.0, 0.0);
        if (fineMicroFade > 1.0e-3) {
            fineMicroNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
                anchorCellBase, anchorFractionBase, deltaWorldMeters, 6, 1, 1.75,
                planetSeed ^ uint2(0x31333739u, 0x4D4F4C54u));
        }

        float activeRiftKelvin = activeMeanChannelKelvin;
        float3 moltenWaveTiltChart = float3(0.0, 0.0, 0.0);
        float3 gapAlbedoRgb = float3(0.055, 0.042, 0.036);
        float gapRoughness = 0.24;
        float driftingRaftMask = 0.0;
        if (gapWaveWeight > 1.0e-3) {
            const UnifiedMagmaGapConvectionSample gapConvection = evaluateUnifiedMagmaGapConvection(
                anchorCellBase, anchorFractionBase, deltaWorldMeters, hierarchy.convectiveFlowDirectionWorld,
                hierarchy.upwellingPoolMask, hierarchy.upwellingIntensity, planetSeed, elapsedSeconds,
                bulkTemperatureKelvin, chartEastWorld, chartUpWorld, chartSouthWorld, radialUpUnit, clampedFootprint);
            activeRiftKelvin = gapConvection.activeChannelKelvin;
            moltenWaveTiltChart = gapConvection.moltenWaveTiltChart;
            gapAlbedoRgb = gapConvection.linearAlbedoRgb;
            gapRoughness = gapConvection.roughness;
            driftingRaftMask = gapConvection.driftingRaftMask;
        }

        const float localRiftKelvin = lerp(baseSlabTopKelvin, activeRiftKelvin, meltGlowScale);
        const float slabTopKelvin = evaluateSlabTopWithHairlineVeinsKelvin(
            baseSlabTopKelvin, localRiftKelvin, bulkTemperatureKelvin, hierarchy.slabAgeUnit,
            hierarchy.secondaryEdgeDistanceMeters, founderVisibility, fineMicroFade, meltGlowScale, clampedFootprint,
            roughnessNoise.x, fineMicroNoise.z, elapsedSeconds);
        const float nearTemperatureKelvin = lerp(
            localRiftKelvin,
            evaluateSlabWallAndTopTemperatureKelvin(hierarchy.slabElevationFactor, slabTopKelvin, localRiftKelvin,
                                                    bulkTemperatureKelvin, hierarchy.subductionOverflowMask),
            superheatSurvival);

        const float effectiveNearSolidMask = saturate(max(solidMask, driftingRaftMask * 0.85));
        resolvedTemperatureKelvin = lerp(macroPhotometricKelvin, nearTemperatureKelvin, shieldVisibility);
        resolvedSolidMask = lerp(macroSolidMask, effectiveNearSolidMask, shieldVisibility);

        const float slabAlbedoModulation = clamp(
            0.72 + 0.28 * hierarchy.slabAgeUnit + 0.22 * roughnessNoise.y + 0.12 * roughnessNoise.x +
                0.24 * fineMicroNoise.x * fineMicroFade - 0.14 * hierarchy.compressionIntensity,
            0.52, 1.42);
        const float3 slabAlbedoRgb = float3(0.068, 0.062, 0.060) * slabAlbedoModulation;
        const float3 nearAlbedoRgb = lerp(gapAlbedoRgb, slabAlbedoRgb, solidMask);
        const float slabRoughness = clamp(
            0.78 - 0.12 * roughnessNoise.y - 0.10 * fineMicroNoise.y * fineMicroFade -
                0.06 * (1.0 - hierarchy.slabAgeUnit) - 0.20 * hierarchy.cliffRimBand +
                0.06 * hierarchy.compressionIntensity,
            0.40, 0.88);
        const float nearRoughness = lerp(gapRoughness, slabRoughness, solidMask);
        resolvedAlbedoRgb = lerp(resolvedAlbedoRgb, nearAlbedoRgb, shieldVisibility);
        resolvedRoughness = lerp(resolvedRoughness, nearRoughness, shieldVisibility);

        const float3 wallChartVector = projectWorldVectorToChartSpace(
            hierarchy.wallDirectionWorldUnit, chartEastWorld, chartUpWorld, chartSouthWorld);
        const float3 wallTangent = wallChartVector - radialUpUnit * dot(wallChartVector, radialUpUnit);
        const float wallTangentLength = length(wallTangent);
        const float3 wallTangentUnit =
            wallTangentLength > 1.0e-4 ? (wallTangent / wallTangentLength) : float3(1.0, 0.0, 0.0);

        // Combine rigid-body 3D plate tilt normal, jagged crag relief, glowing broken cliff bevels, and flowing waves.
        const float3 plateTiltChart = projectWorldVectorToChartSpace(
            -hierarchy.plateTiltSlopeWorld, chartEastWorld, chartUpWorld, chartSouthWorld) * (1.45 * solidMask);
        const float3 cragWorldVector = roughnessNoise * 0.52 + fineMicroNoise * (0.72 * fineMicroFade);
        const float3 cragTiltChart =
            projectWorldVectorToChartSpace(cragWorldVector, chartEastWorld, chartUpWorld, chartSouthWorld) * solidMask;
        const float3 rimBevelTilt = wallTangentUnit * (0.96 * hierarchy.cliffRimBand * superheatSurvival);
        const float waveDetailFade = (1.0 - smoothstep(1.2, 10.0, clampedFootprint)) * meltGlowScale;
        const float3 combinedTilt =
            (plateTiltChart + cragTiltChart + rimBevelTilt + moltenWaveTiltChart * (gapWaveWeight * waveDetailFade)) *
            shieldVisibility;
        const float3 tangentTilt = combinedTilt - geometricNormalUnit * dot(combinedTilt, geometricNormalUnit);
        resolvedNormalUnit = normalize(geometricNormalUnit + tangentTilt);
        const float normalDotView = dot(resolvedNormalUnit, viewDirectionUnit);
        if (normalDotView < 0.03) {
            resolvedNormalUnit = normalize(resolvedNormalUnit + viewDirectionUnit * (0.03 - normalDotView));
        }

        riftRimBounceRadiance = resolveUnifiedMagmaRiftRimBounce(
            hierarchy.primaryInsetMeters, hierarchy.secondaryInsetMeters, hierarchy.secondaryCrackActivation,
            founderVisibility, solidMask, clampedFootprint, meltGlowScale, meanRiftKelvin, localRiftKelvin,
            hierarchy.cliffRimBand, hierarchy.upwellingIntensity, hierarchy.subductionOverflowMask, resolvedNormalUnit,
            radialUpUnit, wallTangentUnit, nearAlbedoRgb) * shieldVisibility;
    }

    output.linearAlbedoRgb = resolvedAlbedoRgb;
    output.roughness = resolvedRoughness;
    output.shadingNormalUnit = resolvedNormalUnit;
    output.emissionTemperatureKelvin = resolvedTemperatureKelvin;
    output.riftRimBounceRadianceRgb = riftRimBounceRadiance;
    output.activeBlendWeight = clampedPlateWeight;
    return output;
}
