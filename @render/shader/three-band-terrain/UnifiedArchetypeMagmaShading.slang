// Unified single-source-of-truth magma crust slab and incandescent rift shading shared identically across Band A
// (VolumetricTerrain, 0..1 km), Band B (BreaklineMeshlet, 1..60 km), and Band C (HorizonEnvelopeRing, 60..224+ km).
// Mirrors CPU InternalMoltenCrustSlabField.hpp bit-for-bit using continuous Nyquist footprint band-limiting and
// 555 nm Wien photometric mean conservation (zero 1 km or 60 km band-seam cutoffs).
// References: Planck (1901); Hon et al. (1994); Solomatov (2000); Pollack, Toon & Khare (1973); Kokaly et al. (2017).
#pragma once

#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "three-band-terrain/UnifiedArchetypeMagmaLattice.slang"

struct UnifiedArchetypeMagmaSurfaceResult {
    float3 linearAlbedoRgb;
    float roughness;
    float3 shadingNormalUnit;
    float emissionTemperatureKelvin;
    float3 riftRimBounceRadianceRgb;
    float activeBlendWeight;
};

float evaluateSlabWallAndTopTemperatureKelvin(float slabElevationFactor, float chilledTopKelvin, float riftKelvin) {
    const float rimEmberHighKelvin = clamp(1250.0, chilledTopKelvin, riftKelvin);
    const float rimEmberLowKelvin = clamp(850.0, chilledTopKelvin, rimEmberHighKelvin);
    float resolvedKelvin = lerp(riftKelvin, rimEmberHighKelvin, smoothstep(0.02, 0.28, slabElevationFactor));
    resolvedKelvin = lerp(resolvedKelvin, rimEmberLowKelvin, smoothstep(0.24, 0.64, slabElevationFactor));
    return lerp(resolvedKelvin, chilledTopKelvin, smoothstep(0.58, 0.88, slabElevationFactor));
}

UnifiedArchetypeMagmaSurfaceResult evaluateUnifiedArchetypeMagmaShading(
    MagmaCrustShaderUniforms magmaCrustUniforms, float moltenPlateWeight, float bulkTemperatureKelvin,
    float2 chartPositionMeters, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float3 geometricNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float horizontalFootprintMeters
) {
    UnifiedArchetypeMagmaSurfaceResult output;
    output.linearAlbedoRgb = float3(0.028, 0.027, 0.029);
    output.roughness = 0.80;
    output.shadingNormalUnit = geometricNormalUnit;
    output.emissionTemperatureKelvin = bulkTemperatureKelvin;
    output.riftRimBounceRadianceRgb = float3(0.0, 0.0, 0.0);
    output.activeBlendWeight = 0.0;

    const float clampedPlateWeight = saturate(moltenPlateWeight);
    if (magmaCrustUniforms.stateParameters.x <= 0.5 || clampedPlateWeight <= 1.0e-3) {
        return output;
    }

    const float solidusKelvin = max(magmaCrustUniforms.stateParameters.z, 800.0);
    const float liquidusKelvin = max(magmaCrustUniforms.stateParameters.w, solidusKelvin + 50.0);
    const float meltoutStartKelvin = magmaCrustUniforms.meltoutBoundsKelvinAndReserved.x;
    const float meltoutCompleteKelvin = max(meltoutStartKelvin + 1.0, magmaCrustUniforms.meltoutBoundsKelvinAndReserved.y);
    const float thermalMeltFraction = smoothstep(solidusKelvin, liquidusKelvin, bulkTemperatureKelvin);
    const float riftOpenness = smoothstep(0.02, 0.75, thermalMeltFraction);
    const float superheatSurvival = 1.0 - smoothstep(meltoutStartKelvin, meltoutCompleteKelvin, bulkTemperatureKelvin);
    const float meltGlowScale = smoothstep(solidusKelvin - 120.0, solidusKelvin + 80.0, bulkTemperatureKelvin);

    const float planetRadiusMeters = max(magmaCrustUniforms.anchorSurfaceChartAndRadius.w, 10000.0);
    const float2 scaledChart = chartPositionMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float3 fragmentSurfaceChart = float3(
        chartPositionMeters.x * inverseLengthFactor,
        -planetRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
        chartPositionMeters.y * inverseLengthFactor);
    const float3 deltaSurfaceChart = fragmentSurfaceChart - magmaCrustUniforms.anchorSurfaceChartAndRadius.xyz;
    const float3 deltaWorldMeters =
        deltaSurfaceChart.x * chartEastWorld + deltaSurfaceChart.y * chartUpWorld +
        deltaSurfaceChart.z * chartSouthWorld;

    const int3 anchorCellBase = magmaCrustUniforms.scales[0].baseCellAndReserved.xyz;
    const float3 anchorFractionBase = magmaCrustUniforms.scales[0].baseFractionAndCellSizeMeters.xyz;
    const uint2 planetSeed = magmaCrustUniforms.scales[0].scaleSeedLowHighAndReserved.xy ^ uint2(0x8897D730u, 0x33BCE3F3u);

    const float clampedFootprint = max(horizontalFootprintMeters, 1.0e-3);
    const float primaryVisibility = 1.0 - smoothstep(3.5, 16.0, clampedFootprint);
    const float secondaryVisibility = 1.0 - smoothstep(1.1, 4.8, clampedFootprint);
    const float macroVisibility =
        smoothstep(3.0, 14.0, clampedFootprint) * (1.0 - smoothstep(26.0, 95.0, clampedFootprint));
    const float megaVisibility =
        smoothstep(24.0, 80.0, clampedFootprint) * (1.0 - smoothstep(180.0, 600.0, clampedFootprint));

    const float meanChilledTopKelvin = min(bulkTemperatureKelvin, 522.0);
    const float meanRiftKelvin = lerp(meanChilledTopKelvin, bulkTemperatureKelvin * 0.965, meltGlowScale);
    const float farExposedFraction = lerp(0.20 * riftOpenness, 1.0, 1.0 - superheatSurvival);
    const float farPhotometricKelvin =
        computeUnifiedMagmaWienMeanKelvin(meanChilledTopKelvin, meanRiftKelvin, farExposedFraction);

    float resolvedTemperatureKelvin = farPhotometricKelvin;
    float resolvedSolidMask = saturate((1.0 - farExposedFraction) * superheatSurvival);
    float3 resolvedAlbedoRgb = lerp(float3(0.042, 0.032, 0.028), float3(0.028, 0.027, 0.029), resolvedSolidMask);
    float resolvedRoughness = lerp(0.30, 0.80, resolvedSolidMask);
    float3 resolvedNormalUnit = geometricNormalUnit;
    float3 riftRimBounceRadiance = float3(0.0, 0.0, 0.0);

    float accumulatedWeight = 0.0;
    float accumulatedTemperatureKelvin = 0.0;
    float accumulatedSolidMask = 0.0;

    if (primaryVisibility > 1.0e-3) {
        const float3 domainWarp = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 1, 10.5,
            planetSeed ^ uint2(0x454E5731u, 0x4D4F4C54u));
        const float3 roughnessNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 5, 2, 4.2,
            planetSeed ^ uint2(0x454E5231u, 0x4D4F4C54u));
        const UnifiedMagmaVoronoiCellHit primaryHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters + domainWarp * 2.6, 21, 52, 26.0,
            planetSeed ^ uint2(0x54454E31u, 0x004D4F4Cu));

        const float primaryRiftHalfWidth = 2.25 * riftOpenness;
        const float primaryInsetMeters = primaryHit.edgeDistanceMeters - primaryRiftHalfWidth;
        const float primaryWallWidth = max(1.35, 1.35 * clampedFootprint);
        const float primarySlabFactor = smoothstep(0.0, primaryWallWidth, primaryInsetMeters);

        float secondarySlabFactor = 1.0;
        if (secondaryVisibility > 1.0e-3) {
            const UnifiedMagmaVoronoiCellHit secondaryHit = evaluateUnifiedMagmaVoronoiCell(
                anchorCellBase, anchorFractionBase, deltaWorldMeters + domainWarp * 0.85, 21, 17, 8.5,
                planetSeed ^ uint2(0x54454E32u, 0x004D4F4Cu));
            const float secondaryCrackActivation = smoothstep(-0.18, 0.25, roughnessNoise.z);
            const float secondaryRiftHalfWidth = primaryRiftHalfWidth * 0.34 * secondaryCrackActivation;
            const float secondaryInsetMeters = secondaryHit.edgeDistanceMeters - secondaryRiftHalfWidth;
            const float secondaryWallWidth = max(0.72 * 1.35, 1.35 * clampedFootprint);
            const float rawSecondarySlab = smoothstep(0.0, secondaryWallWidth, secondaryInsetMeters);
            secondarySlabFactor = 1.0 - (secondaryVisibility * secondaryCrackActivation) * (1.0 - rawSecondarySlab);
        }

        const float slabFactor = saturate(primarySlabFactor * secondarySlabFactor);
        const float solidMask = saturate(slabFactor * superheatSurvival);
        const float slabAgeUnit = magmaHashToUnitFloat(
            advanceMagmaSplitMix64(primaryHit.cellHash ^ uint2(0x27220A95u, 0x517CC1B7u)));
        const float chilledTopKelvin = min(bulkTemperatureKelvin, lerp(480.0, 565.0, slabAgeUnit));
        const float slowConvectionPhase =
            0.5 + 0.5 * sin(roughnessNoise.y * 3.14159 + magmaCrustUniforms.stateParameters.y * 0.12);
        const float convectiveFilament = lerp(0.5 + 0.5 * roughnessNoise.y, slowConvectionPhase, 0.35);
        const float activeRiftKelvin = bulkTemperatureKelvin * (0.93 + 0.07 * convectiveFilament);
        const float localRiftKelvin = lerp(chilledTopKelvin, activeRiftKelvin, meltGlowScale);
        const float primaryTemperatureKelvin = lerp(
            localRiftKelvin, evaluateSlabWallAndTopTemperatureKelvin(slabFactor, chilledTopKelvin, localRiftKelvin),
            superheatSurvival);

        accumulatedTemperatureKelvin += primaryTemperatureKelvin * primaryVisibility;
        accumulatedSolidMask += solidMask * primaryVisibility;
        accumulatedWeight += primaryVisibility;

        const float fineMicroFade = (1.0 - smoothstep(0.18, 1.40, clampedFootprint)) * primaryVisibility;
        float3 fineMicroNoise = float3(0.0, 0.0, 0.0);
        if (fineMicroFade > 1.0e-3) {
            fineMicroNoise = evaluateUnifiedMagmaVectorNoiseThreeDimensional(
                anchorCellBase, anchorFractionBase, deltaWorldMeters, 6, 1, 1.75,
                planetSeed ^ uint2(0x31333739u, 0x4D4F4C54u));
        }

        const float slabAlbedoModulation = clamp(
            0.84 + 0.16 * slabAgeUnit + 0.20 * roughnessNoise.y + 0.14 * fineMicroNoise.x * fineMicroFade, 0.62, 1.38);
        const float3 slabAlbedoRgb = float3(0.028, 0.027, 0.029) * slabAlbedoModulation;
        resolvedAlbedoRgb = lerp(float3(0.042, 0.032, 0.028), slabAlbedoRgb, solidMask);
        const float slabRoughness =
            clamp(0.80 - 0.08 * roughnessNoise.y - 0.07 * fineMicroNoise.y * fineMicroFade, 0.68, 0.90);
        resolvedRoughness = lerp(0.30, slabRoughness, solidMask);

        const float3 wallChartVector = float3(
            dot(primaryHit.wallDirectionWorldUnit, chartEastWorld),
            dot(primaryHit.wallDirectionWorldUnit, chartUpWorld),
            dot(primaryHit.wallDirectionWorldUnit, chartSouthWorld));
        const float3 wallTangent = wallChartVector - radialUpUnit * dot(wallChartVector, radialUpUnit);
        const float wallTangentLength = length(wallTangent);
        const float3 wallTangentUnit =
            wallTangentLength > 1.0e-4 ? (wallTangent / wallTangentLength) : float3(1.0, 0.0, 0.0);

        const float cliffRimBand = 4.0 * slabFactor * (1.0 - slabFactor);
        const float3 cragTiltChart = (roughnessNoise * 0.18 + fineMicroNoise * (0.28 * fineMicroFade)) * solidMask;
        const float3 rimBevelTilt = wallTangentUnit * (0.42 * cliffRimBand * superheatSurvival);
        const float3 combinedTilt = (cragTiltChart + rimBevelTilt) * primaryVisibility;
        const float3 tangentTilt = combinedTilt - geometricNormalUnit * dot(combinedTilt, geometricNormalUnit);
        resolvedNormalUnit = normalize(geometricNormalUnit + tangentTilt);
        const float normalDotView = dot(resolvedNormalUnit, viewDirectionUnit);
        if (normalDotView < 0.03) {
            resolvedNormalUnit = normalize(resolvedNormalUnit + viewDirectionUnit * (0.03 - normalDotView));
        }

        const float closeRangeRimBounceFade = 1.0 - smoothstep(0.15, 0.75, clampedFootprint);
        const float rimBounceProximity = (1.0 - smoothstep(0.0, 3.6, max(primaryInsetMeters, 0.0))) * solidMask *
                                         closeRangeRimBounceFade * meltGlowScale;
        if (rimBounceProximity > 1.0e-3) {
            const float3 riftEmissionRadiance =
                resolveSurfaceEmissionRadiance(localRiftKelvin, float4(0.0, 0.0, 0.0, 0.0));
            const float wallFacing = saturate(0.22 + 0.78 * dot(resolvedNormalUnit, wallTangentUnit));
            riftRimBounceRadiance = resolvedAlbedoRgb * riftEmissionRadiance * (0.42 * rimBounceProximity * wallFacing);
        }
    }

    if (macroVisibility > 1.0e-3) {
        const UnifiedMagmaVoronoiCellHit macroHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 16, 168.0,
            planetSeed ^ uint2(0x4D414352u, 0x004D4F33u));
        const float macroSlabFactor = smoothstep(0.0, max(8.0, 1.35 * clampedFootprint),
                                                 macroHit.edgeDistanceMeters - 10.5 * riftOpenness);
        const float macroTemperatureKelvin = lerp(
            meanRiftKelvin, evaluateSlabWallAndTopTemperatureKelvin(macroSlabFactor, meanChilledTopKelvin, meanRiftKelvin),
            superheatSurvival);
        accumulatedTemperatureKelvin += macroTemperatureKelvin * macroVisibility;
        accumulatedSolidMask += saturate(macroSlabFactor * superheatSurvival) * macroVisibility;
        accumulatedWeight += macroVisibility;
    }

    if (megaVisibility > 1.0e-3) {
        const UnifiedMagmaVoronoiCellHit megaHit = evaluateUnifiedMagmaVoronoiCell(
            anchorCellBase, anchorFractionBase, deltaWorldMeters, 1, 100, 1050.0,
            planetSeed ^ uint2(0x4D454741u, 0x004D4F34u));
        const float megaSlabFactor = smoothstep(0.0, max(48.0, 1.35 * clampedFootprint),
                                                megaHit.edgeDistanceMeters - 62.0 * riftOpenness);
        const float megaTemperatureKelvin = lerp(
            meanRiftKelvin, evaluateSlabWallAndTopTemperatureKelvin(megaSlabFactor, meanChilledTopKelvin, meanRiftKelvin),
            superheatSurvival);
        accumulatedTemperatureKelvin += megaTemperatureKelvin * megaVisibility;
        accumulatedSolidMask += saturate(megaSlabFactor * superheatSurvival) * megaVisibility;
        accumulatedWeight += megaVisibility;
    }

    if (accumulatedWeight > 1.0e-4) {
        const float resolvedBlend = saturate(accumulatedWeight);
        const float scaleCombinedTemperature = accumulatedTemperatureKelvin / accumulatedWeight;
        const float scaleCombinedSolidMask = accumulatedSolidMask / accumulatedWeight;
        resolvedTemperatureKelvin = lerp(farPhotometricKelvin, scaleCombinedTemperature, resolvedBlend);
        resolvedSolidMask = lerp(resolvedSolidMask, scaleCombinedSolidMask, resolvedBlend);
        if (primaryVisibility <= 1.0e-3) {
            resolvedAlbedoRgb = lerp(float3(0.042, 0.032, 0.028), float3(0.028, 0.027, 0.029), resolvedSolidMask);
            resolvedRoughness = lerp(0.30, 0.80, resolvedSolidMask);
        }
    }

    output.linearAlbedoRgb = resolvedAlbedoRgb;
    output.roughness = resolvedRoughness;
    output.shadingNormalUnit = resolvedNormalUnit;
    output.emissionTemperatureKelvin = resolvedTemperatureKelvin;
    output.riftRimBounceRadianceRgb = riftRimBounceRadiance;
    output.activeBlendWeight = clampedPlateWeight;
    return output;
}
