// Unified single-source-of-truth magma crust slab and incandescent rift shading shared identically across Band A
// (VolumetricTerrain, 0..1 km), Band B (BreaklineMeshlet, 1..60 km), and Band C (HorizonEnvelopeRing, 60..224+ km).
// Mirrors CPU InternalMoltenCrustSlabField.hpp bit-for-bit using continuous Nyquist footprint band-limiting and
// 555 nm Wien photometric mean conservation (zero 1 km or 60 km band-seam cutoffs).
// References: Planck (1901); Hon et al. (1994); Solomatov (2000); Pollack, Toon & Khare (1973); Kokaly et al. (2017).
#pragma once

#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaConvection.slang"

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

    const int3 anchorCellBase = magmaCrustUniforms.scales[0].baseCellAndReserved.xyz;
    const float3 anchorFractionBase = magmaCrustUniforms.scales[0].baseFractionAndCellSizeMeters.xyz;
    const uint2 planetSeed = magmaCrustUniforms.scales[0].scaleSeedLowHighAndReserved.xy ^ uint2(0x8897D730u, 0x33BCE3F3u);

    const float clampedFootprint = max(horizontalFootprintMeters, 1.0e-3);
    const float primaryVisibility = 1.0 - smoothstep(2.2, 8.5, clampedFootprint);
    const float secondaryVisibility = 1.0 - smoothstep(0.9, 4.0, clampedFootprint);
    const float intermediateVisibility =
        smoothstep(1.8, 7.0, clampedFootprint) * (1.0 - smoothstep(11.0, 34.0, clampedFootprint));
    const float macroVisibility =
        smoothstep(9.0, 28.0, clampedFootprint) * (1.0 - smoothstep(45.0, 130.0, clampedFootprint));
    const float megaVisibility =
        smoothstep(38.0, 110.0, clampedFootprint) * (1.0 - smoothstep(180.0, 520.0, clampedFootprint));

    const float meanSlabTopWienKelvin = evaluateMeanSlabTopWienKelvin(bulkTemperatureKelvin);
    const float activeMeanChannelKelvin = evaluateMeanMoltenChannelWienKelvin(bulkTemperatureKelvin);
    const float meanRiftKelvin = lerp(meanSlabTopWienKelvin, activeMeanChannelKelvin, meltGlowScale);
    const float farExposedFraction = lerp(0.22 * riftOpenness, 1.0, 1.0 - superheatSurvival);
    const float farPhotometricKelvin =
        computeUnifiedMagmaWienMeanKelvin(meanSlabTopWienKelvin, meanRiftKelvin, farExposedFraction);

    float resolvedTemperatureKelvin = farPhotometricKelvin;
    float resolvedSolidMask = saturate((1.0 - farExposedFraction) * superheatSurvival);
    float3 primaryAlbedoRgb = lerp(float3(0.055, 0.042, 0.036), float3(0.088, 0.076, 0.070), resolvedSolidMask);
    float primaryRoughness = lerp(0.28, 0.76, resolvedSolidMask);
    float3 resolvedAlbedoRgb = primaryAlbedoRgb;
    float resolvedRoughness = primaryRoughness;
    float3 resolvedNormalUnit = geometricNormalUnit;
    float3 riftRimBounceRadiance = float3(0.0, 0.0, 0.0);

    float accumulatedWeight = 0.0;
    float accumulatedTemperatureKelvin = 0.0;
    float accumulatedSolidMask = 0.0;

    if (primaryVisibility > 1.0e-3) {
        const float3 domainWarp = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 3, 4, 14.0,
            planetSeed ^ uint2(0x454E5731u, 0x4D4F4C54u));
        const float3 roughnessNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 2, 1, 5.25,
            planetSeed ^ uint2(0x454E5231u, 0x4D4F4C54u));
        const UnifiedMagmaVoronoiCellHit primaryHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters + domainWarp * 1.10, 3, 8, 28.0,
            planetSeed ^ uint2(0x54454E31u, 0x004D4F4Cu));

        const float primaryRiftWidthModulation = 0.78 + 0.44 * (0.5 + 0.5 * roughnessNoise.z);
        const float primaryRiftHalfWidth = 1.05 * primaryRiftWidthModulation * riftOpenness;
        const float primaryInsetMeters = primaryHit.edgeDistanceMeters - primaryRiftHalfWidth;
        const float primaryWallWidth = max(0.65, 1.35 * clampedFootprint);
        const float primarySlabFactor = smoothstep(0.0, primaryWallWidth, primaryInsetMeters);
        const float slabAgeUnit = resolveDynamicSlabAgeUnit(primaryHit.cellHash, primaryInsetMeters, elapsedSeconds);

        float secondarySlabFactor = 1.0;
        float secondaryEdgeDistanceMeters = 10.0;
        float secondaryInsetMeters = 10.0;
        float secondaryCrackActivation = 0.0;
        if (secondaryVisibility > 1.0e-3) {
            const UnifiedMagmaVoronoiCellHit secondaryHit = evaluateUnifiedMagmaVoronoiCell(
                anchorCellBase, anchorFractionBase, deltaWorldMeters + domainWarp * 0.30, 1, 1, 10.5,
                planetSeed ^ uint2(0x54454E32u, 0x004D4F4Cu));
            secondaryEdgeDistanceMeters = secondaryHit.edgeDistanceMeters;
            secondaryCrackActivation =
                smoothstep(0.10, 0.55, roughnessNoise.z) * (0.45 + 0.55 * (1.0 - slabAgeUnit));
            const float secondaryRiftHalfWidth = primaryRiftHalfWidth * 0.16 * secondaryCrackActivation;
            secondaryInsetMeters = secondaryEdgeDistanceMeters - secondaryRiftHalfWidth;
            const float secondaryWallWidth = max(0.38, 1.35 * clampedFootprint);
            const float rawSecondarySlab = smoothstep(0.0, secondaryWallWidth, secondaryInsetMeters);
            secondarySlabFactor = 1.0 - (secondaryVisibility * secondaryCrackActivation) * (1.0 - rawSecondarySlab);
        }

        const float slabFactor = saturate(primarySlabFactor * secondarySlabFactor);
        const float solidMask = saturate(slabFactor * superheatSurvival);
        const float moltenGapMask = saturate(1.0 - solidMask);
        const float gapWaveWeight = moltenGapMask * moltenGapMask;
        const float cliffRimBand = 4.0 * slabFactor * (1.0 - slabFactor);

        const float baseSlabTopKelvin =
            evaluatePerSlabTopTemperatureKelvin(slabAgeUnit, bulkTemperatureKelvin) *
            evaluateSlabCenterConductionScale(primaryInsetMeters, 3.5);

        const float fineMicroFade = (1.0 - smoothstep(0.18, 1.40, clampedFootprint)) * primaryVisibility;
        float3 fineMicroNoise = float3(0.0, 0.0, 0.0);
        if (fineMicroFade > 1.0e-3) {
            fineMicroNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
                anchorCellBase, anchorFractionBase, deltaWorldMeters, 6, 1, 1.75,
                planetSeed ^ uint2(0x31333739u, 0x4D4F4C54u));
        }

        float activeRiftKelvin = activeMeanChannelKelvin;
        float3 moltenWaveTiltChart = float3(0.0, 0.0, 0.0);
        float3 gapAlbedoRgb = float3(0.055, 0.042, 0.036);
        float gapRoughness = 0.28;
        if (gapWaveWeight > 1.0e-3) {
            const UnifiedMagmaGapConvectionSample gapConvection = evaluateUnifiedMagmaGapConvection(
                anchorCellBase, anchorFractionBase, deltaWorldMeters, planetSeed, elapsedSeconds,
                bulkTemperatureKelvin, chartEastWorld, chartUpWorld, chartSouthWorld, radialUpUnit);
            activeRiftKelvin = gapConvection.activeChannelKelvin;
            moltenWaveTiltChart = gapConvection.moltenWaveTiltChart;
            gapAlbedoRgb = gapConvection.linearAlbedoRgb;
            gapRoughness = gapConvection.roughness;
        }

        const float localRiftKelvin = lerp(baseSlabTopKelvin, activeRiftKelvin, meltGlowScale);
        const float slabTopKelvin = evaluateSlabTopWithHairlineVeinsKelvin(
            baseSlabTopKelvin, localRiftKelvin, bulkTemperatureKelvin, slabAgeUnit, secondaryEdgeDistanceMeters,
            secondaryVisibility, fineMicroFade, meltGlowScale, clampedFootprint, roughnessNoise.x, fineMicroNoise.z);
        const float primaryTemperatureKelvin = lerp(
            localRiftKelvin,
            evaluateSlabWallAndTopTemperatureKelvin(slabFactor, slabTopKelvin, localRiftKelvin, bulkTemperatureKelvin),
            superheatSurvival);

        accumulatedTemperatureKelvin += primaryTemperatureKelvin * primaryVisibility;
        accumulatedSolidMask += solidMask * primaryVisibility;
        accumulatedWeight += primaryVisibility;

        const float slabAlbedoModulation = clamp(
            0.80 + 0.24 * slabAgeUnit + 0.24 * roughnessNoise.y + 0.10 * roughnessNoise.x +
                0.22 * fineMicroNoise.x * fineMicroFade,
            0.60, 1.45);
        const float3 slabAlbedoRgb = float3(0.088, 0.076, 0.070) * slabAlbedoModulation;
        primaryAlbedoRgb = lerp(gapAlbedoRgb, slabAlbedoRgb, solidMask);
        const float slabRoughness = clamp(
            0.76 - 0.12 * roughnessNoise.y - 0.10 * fineMicroNoise.y * fineMicroFade - 0.06 * (1.0 - slabAgeUnit) -
                0.22 * cliffRimBand,
            0.42, 0.86);
        primaryRoughness = lerp(gapRoughness, slabRoughness, solidMask);

        const float3 wallChartVector = projectWorldVectorToChartSpace(
            primaryHit.wallDirectionWorldUnit, chartEastWorld, chartUpWorld, chartSouthWorld);
        const float3 wallTangent = wallChartVector - radialUpUnit * dot(wallChartVector, radialUpUnit);
        const float wallTangentLength = length(wallTangent);
        const float3 wallTangentUnit =
            wallTangentLength > 1.0e-4 ? (wallTangent / wallTangentLength) : float3(1.0, 0.0, 0.0);

        const float3 cragWorldVector = roughnessNoise * 0.36 + fineMicroNoise * (0.55 * fineMicroFade);
        const float3 cragTiltChart =
            projectWorldVectorToChartSpace(cragWorldVector, chartEastWorld, chartUpWorld, chartSouthWorld) * solidMask;
        const float3 rimBevelTilt = wallTangentUnit * (0.68 * cliffRimBand * superheatSurvival);
        const float waveDetailFade = (1.0 - smoothstep(0.6, 5.0, clampedFootprint)) * meltGlowScale;
        const float3 combinedTilt =
            (cragTiltChart + rimBevelTilt + moltenWaveTiltChart * (gapWaveWeight * waveDetailFade)) * primaryVisibility;
        const float3 tangentTilt = combinedTilt - geometricNormalUnit * dot(combinedTilt, geometricNormalUnit);
        resolvedNormalUnit = normalize(geometricNormalUnit + tangentTilt);
        const float normalDotView = dot(resolvedNormalUnit, viewDirectionUnit);
        if (normalDotView < 0.03) {
            resolvedNormalUnit = normalize(resolvedNormalUnit + viewDirectionUnit * (0.03 - normalDotView));
        }

        riftRimBounceRadiance = resolveUnifiedMagmaRiftRimBounce(
            primaryInsetMeters, secondaryInsetMeters, secondaryCrackActivation, secondaryVisibility, solidMask,
            clampedFootprint, meltGlowScale, meanRiftKelvin, localRiftKelvin, cliffRimBand, resolvedNormalUnit,
            radialUpUnit, wallTangentUnit, primaryAlbedoRgb);
    }

    if (intermediateVisibility > 1.0e-3) {
        accumulateCoarseMagmaScaleContribution(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 8, 84.0,
            planetSeed ^ uint2(0x4D494450u, 0x004D4F32u), 1.95, 3.15 * riftOpenness, clampedFootprint,
            intermediateVisibility, elapsedSeconds, bulkTemperatureKelvin, activeMeanChannelKelvin, meltGlowScale,
            superheatSurvival, accumulatedTemperatureKelvin, accumulatedSolidMask, accumulatedWeight);
    }
    if (macroVisibility > 1.0e-3) {
        accumulateCoarseMagmaScaleContribution(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 24, 252.0,
            planetSeed ^ uint2(0x4D414352u, 0x004D4F33u), 5.85, 9.45 * riftOpenness, clampedFootprint, macroVisibility,
            elapsedSeconds, bulkTemperatureKelvin, activeMeanChannelKelvin, meltGlowScale, superheatSurvival,
            accumulatedTemperatureKelvin, accumulatedSolidMask, accumulatedWeight);
    }
    if (megaVisibility > 1.0e-3) {
        accumulateCoarseMagmaScaleContribution(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 72, 756.0,
            planetSeed ^ uint2(0x4D454741u, 0x004D4F34u), 17.5, 28.35 * riftOpenness, clampedFootprint, megaVisibility,
            elapsedSeconds, bulkTemperatureKelvin, activeMeanChannelKelvin, meltGlowScale, superheatSurvival,
            accumulatedTemperatureKelvin, accumulatedSolidMask, accumulatedWeight);
    }

    if (accumulatedWeight > 1.0e-4) {
        const float resolvedBlend = saturate(accumulatedWeight);
        const float scaleCombinedTemperature = accumulatedTemperatureKelvin / accumulatedWeight;
        const float scaleCombinedSolidMask = accumulatedSolidMask / accumulatedWeight;
        resolvedTemperatureKelvin = lerp(farPhotometricKelvin, scaleCombinedTemperature, resolvedBlend);
        resolvedSolidMask = lerp(resolvedSolidMask, scaleCombinedSolidMask, resolvedBlend);
        const float3 coarseAlbedoRgb = lerp(float3(0.055, 0.042, 0.036), float3(0.088, 0.076, 0.070), resolvedSolidMask);
        const float coarseRoughness = lerp(0.28, 0.76, resolvedSolidMask);
        const float primaryShare = primaryVisibility / max(accumulatedWeight, 1.0);
        resolvedAlbedoRgb = lerp(coarseAlbedoRgb, primaryAlbedoRgb, primaryShare);
        resolvedRoughness = lerp(coarseRoughness, primaryRoughness, primaryShare);
    }

    output.linearAlbedoRgb = resolvedAlbedoRgb;
    output.roughness = resolvedRoughness;
    output.shadingNormalUnit = resolvedNormalUnit;
    output.emissionTemperatureKelvin = resolvedTemperatureKelvin;
    output.riftRimBounceRadianceRgb = riftRimBounceRadiance;
    output.activeBlendWeight = clampedPlateWeight;
    return output;
}
