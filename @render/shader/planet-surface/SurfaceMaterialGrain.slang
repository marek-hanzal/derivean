// ALU-only band-limited multi-scale rock/sediment/snow micro-normals, Toksvig sub-pixel slope variance transfer
// (Toksvig 2005), and steep-slope geological stratigraphic rock bedding built on SurfaceNoisePrimitives.slang.
// Zero texture fetches and zero discard (Perlin 2002; Jarzynski & Olano 2020; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "planet-surface/SurfaceRockCleavage.slang"

struct SurfaceMicroReliefSample {
    float3 albedoTintMultiplier;
    float3 perturbedNormalUnit;
    float unresolvedNormalVariance;
    float snowCrystalSparkle;
    float refinedSnowIceCover;
};

// Band-limited asymmetric stepped stratigraphic caprock ledge (steep riser + flat bench) whose sharpness relaxes
// smoothly when vertical pixel footprint approaches wavelength (zero curved-cliff zebra Moire).
float2 evaluateSteppedStratigraphicLedgeOneDimensional(float elevationMeters, float wavelengthMeters,
    float effectiveVerticalFootprintMeters, uint layerSalt) {
    const float scaledElevation = elevationMeters / wavelengthMeters;
    const float layerFloor = floor(scaledElevation);
    const uint baseLayer = asuint(int(layerFloor) + 0x20000000);
    const float lowerValue = surfaceGrainHash(uint3(baseLayer, layerSalt, 193u)) * 2.0 - 1.0;
    const float upperValue = surfaceGrainHash(uint3(baseLayer + 1u, layerSalt, 193u)) * 2.0 - 1.0;
    const float stepGain = clamp(wavelengthMeters / max(4.0 * effectiveVerticalFootprintMeters, wavelengthMeters * 0.12), 1.0, 6.0);
    const float riserParameter = saturate(((scaledElevation - layerFloor) - 0.18 * (1.0 - 1.0 / stepGain)) * stepGain);
    const float fade = riserParameter * riserParameter * riserParameter * (riserParameter * (6.0 * riserParameter - 15.0) + 10.0);
    const float fadeDerivative = 30.0 * riserParameter * riserParameter * (riserParameter - 1.0) * (riserParameter - 1.0);
    const float dampedStepSlope = stepGain / (1.0 + 0.30 * (stepGain - 1.0));
    return float2(lerp(lowerValue, upperValue, fade), (upperValue - lowerValue) * (fadeDerivative * dampedStepSlope) / wavelengthMeters);
}

SurfaceMicroReliefSample evaluateSurfaceMicroReliefAndStrata(
    float3 voxelCoordinates, uint2 originCells, float surfaceElevationMeters, float horizontalFootprintMeters,
    float verticalFootprintMeters, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float eyeDistanceMeters, float4 surfaceOpticalChannels, float mineralGrainScale, float4 geologicalStructure
) {
    SurfaceMicroReliefSample result;
    result.albedoTintMultiplier = float3(1.0, 1.0, 1.0);
    result.perturbedNormalUnit = surfaceNormalUnit;
    result.unresolvedNormalVariance = 0.0;
    result.snowCrystalSparkle = 0.0;
    const UnpackedGeologicalStructure geological = unpackGeologicalStructure(geologicalStructure);

    const float wetness = saturate(surfaceOpticalChannels.y);
    const float exposedBedrockStrata = saturate(surfaceOpticalChannels.z);
    const float rawSnowIceCover = saturate(surfaceOpticalChannels.w);
    result.refinedSnowIceCover = rawSnowIceCover;
    const float clampedGrainScale = saturate(mineralGrainScale);

    // Band-limit every octave strictly from screen-space world footprint + eye-distance floor (zero shimmer/aliasing).
    const float effectiveFootprintMeters = max(horizontalFootprintMeters, eyeDistanceMeters * 0.0011);
    const float effectiveVerticalFootprintMeters = max(verticalFootprintMeters, effectiveFootprintMeters * 0.25);

    const float3 voxelFloor = floor(voxelCoordinates);
    const float3 voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedVoxelCell =
        asuint(int3(voxelFloor)) + uint3(originCells.x, 0u, originCells.y) + uint3(0x40000000u, 0x40000000u, 0x40000000u);

    // Continuous mineral grain scale weights across 0.15 m (sand/snow), 0.85 m (granite/sandstone), 4.2 m (basalt), 22 m (talus).
    const float fineScalePreference = lerp(1.18, 0.55, clampedGrainScale);
    const float mediumScalePreference = lerp(0.55, 1.15, smoothstep(0.0, 0.55, clampedGrainScale));
    const float coarseScalePreference = lerp(0.35, 1.25, smoothstep(0.25, 1.0, clampedGrainScale));
    const float macroScalePreference = lerp(0.30, 1.05, clampedGrainScale);
    const float sastrugiCoarsePreference = lerp(coarseScalePreference, 0.82, rawSnowIceCover);
    const float sastrugiMacroPreference = lerp(macroScalePreference, 0.90, rawSnowIceCover);

    const float closeMicroSmoothnessAttenuation = (1.0 - 0.55 * rawSnowIceCover) * (1.0 - 0.70 * wetness);
    const float driftReliefAttenuation = (1.0 - 0.18 * rawSnowIceCover) * (1.0 - 0.70 * wetness);
    const float dryMicroDetailRetention = 1.0 - smoothstep(0.78, 0.96, wetness);

    float signedAlbedoNoise = 0.0;
    float3 combinedGradientChart = float3(0.0, 0.0, 0.0);
    float unresolvedVariance = 0.0;
    float macroWarpNoise = 0.0;
    float3 mediumNoiseGradient = float3(0.0, 0.0, 0.0);
    float coarseNoiseValue = 0.0;
    float3 coarseNoiseGradient = float3(0.0, 0.0, 0.0);
    float3 macroNoiseGradient = float3(0.0, 0.0, 0.0);

    // Octave 0 (~0.154 m = 8/13 voxel cell): fine crystalline micro-sparkle & sand/snow ripples.
    const float weightFine =
        (1.0 - smoothstep(0.028, 0.075, effectiveFootprintMeters)) * (1.0 - smoothstep(18.0, 42.0, eyeDistanceMeters)) *
        dryMicroDetailRetention;
    const float fineSlopeAmplitude = 0.085 * fineScalePreference * closeMicroSmoothnessAttenuation;
    unresolvedVariance += fineSlopeAmplitude * fineSlopeAmplitude * max(1.0 - weightFine * weightFine, 0.0);
    if (weightFine > 1.0e-3) {
        const float4 sampleFine = evaluateRebaseInvariantOctaveThreeDimensional(biasedVoxelCell, voxelFraction, 13u, 3u, uint3(17u, 53u, 97u));
        signedAlbedoNoise += 0.24 * fineScalePreference * sampleFine.x * weightFine;
        combinedGradientChart += sampleFine.yzw * (fineSlopeAmplitude * weightFine);
        result.snowCrystalSparkle = pow(saturate(sampleFine.x * 1.45), 4.0) * weightFine;
    }

    // Octave 1 (~0.842 m): granite/sandstone/basalt fracture grain.
    const float weightMedium = (1.0 - smoothstep(0.15, 0.42, effectiveFootprintMeters)) * dryMicroDetailRetention;
    const float mediumSlopeAmplitude = 0.115 * mediumScalePreference * closeMicroSmoothnessAttenuation;
    unresolvedVariance += mediumSlopeAmplitude * mediumSlopeAmplitude * max(1.0 - weightMedium * weightMedium, 0.0);
    if (weightMedium > 1.0e-3) {
        const float4 sampleMedium = evaluateRebaseInvariantOctaveThreeDimensional(biasedVoxelCell, voxelFraction, 19u, 6u, uint3(211u, 131u, 37u));
        signedAlbedoNoise += 0.30 * mediumScalePreference * sampleMedium.x * weightMedium;
        combinedGradientChart += sampleMedium.yzw * (mediumSlopeAmplitude * weightMedium);
        mediumNoiseGradient = sampleMedium.yzw * weightMedium;
    }

    // Octave 2 (~4.27 m): rock outcrop blocks, talus facets, and wind-scoured snow sastrugi.
    const float weightCoarse = 1.0 - smoothstep(0.75, 2.15, effectiveFootprintMeters);
    const float coarseSlopeAmplitude = 0.095 * sastrugiCoarsePreference * driftReliefAttenuation;
    unresolvedVariance += coarseSlopeAmplitude * coarseSlopeAmplitude * max(1.0 - weightCoarse * weightCoarse, 0.0);
    if (weightCoarse > 1.0e-3) {
        const float4 sampleCoarse = evaluateRebaseInvariantOctaveThreeDimensional(biasedVoxelCell, voxelFraction, 15u, 8u, uint3(389u, 277u, 613u));
        signedAlbedoNoise += 0.26 * coarseScalePreference * sampleCoarse.x * weightCoarse;
        combinedGradientChart += sampleCoarse.yzw * (coarseSlopeAmplitude * weightCoarse);
        macroWarpNoise += 0.45 * sampleCoarse.x * weightCoarse;
        coarseNoiseValue = sampleCoarse.x * weightCoarse;
        coarseNoiseGradient = sampleCoarse.yzw * weightCoarse;
    }

    // Octave 3 (~22.26 m): broad geological weathering, snowdrift undulations, & lateral strata dip warp.
    const float weightMacro = 1.0 - smoothstep(4.0, 11.5, effectiveFootprintMeters);
    if (weightMacro > 1.0e-3) {
        const float4 sampleMacro = evaluateRebaseInvariantOctaveThreeDimensional(biasedVoxelCell, voxelFraction, 23u, 11u, uint3(733u, 919u, 521u));
        const float macroRegolithNormalScale = lerp(0.55, 1.0, max(exposedBedrockStrata, rawSnowIceCover));
        signedAlbedoNoise += 0.20 * macroScalePreference * sampleMacro.x * weightMacro;
        combinedGradientChart +=
            sampleMacro.yzw * (0.055 * macroRegolithNormalScale * sastrugiMacroPreference * driftReliefAttenuation * weightMacro);
        macroWarpNoise += 1.90 * sampleMacro.x * weightMacro;
        macroNoiseGradient = sampleMacro.yzw * weightMacro;
    }

    // Smooth division-free sub-vertex snow drift/scour breakup inside vertex transition zones (exact 0 and 1 untouched).
    const float surfaceUpwardCosine = saturate(dot(surfaceNormalUnit, radialUpUnit));
    const float transitionBand = 4.0 * rawSnowIceCover * (1.0 - rawSnowIceCover);
    const float deltaSnow = clamp(signedAlbedoNoise * 0.44, -0.32, 0.32) * transitionBand;
    const float snowIceCover = saturate(rawSnowIceCover + deltaSnow);
    result.refinedSnowIceCover = snowIceCover;

    // Geological stratigraphic rock bedding strictly on steep slopes (strictly 0.0 on flat ground upwardFacing >= 0.85).
    const float steepness = smoothstep(0.18, 0.65, 1.0 - surfaceUpwardCosine);
    const float strataWeight =
        steepness * max(exposedBedrockStrata, smoothstep(0.45, 0.85, 1.0 - surfaceUpwardCosine)) *
        (1.0 - 0.85 * snowIceCover);

    float3 strataAlbedoMultiplier = float3(1.0, 1.0, 1.0);
    float strataLedgeSlope = 0.0;
    if (strataWeight > 1.0e-4) {
        const float warpedElevationMeters = surfaceElevationMeters + macroWarpNoise;
        const float fineBedWeight = 1.0 - smoothstep(0.16, 0.45, effectiveVerticalFootprintMeters);
        const float mediumBedWeight = 1.0 - smoothstep(0.70, 1.90, effectiveVerticalFootprintMeters);
        const float broadBedWeight = 1.0 - smoothstep(2.80, 7.80, effectiveVerticalFootprintMeters);

        float strataSignal = 0.0;
        float strataMineralChroma = 0.0;
        if (fineBedWeight > 1.0e-3) {
            const float2 fineBed = evaluateSteppedStratigraphicLedgeOneDimensional(
                warpedElevationMeters, 0.85, effectiveVerticalFootprintMeters, 41u);
            strataSignal += 0.34 * fineBed.x * fineBedWeight;
            strataLedgeSlope += 0.14 * fineBed.y * fineBedWeight;
        }
        if (mediumBedWeight > 1.0e-3) {
            const float2 mediumBed = evaluateSteppedStratigraphicLedgeOneDimensional(
                warpedElevationMeters, 3.50, effectiveVerticalFootprintMeters, 179u);
            strataSignal += 0.46 * mediumBed.x * mediumBedWeight;
            strataMineralChroma += 0.60 * mediumBed.x * mediumBedWeight;
            strataLedgeSlope += 0.44 * mediumBed.y * mediumBedWeight;
        }
        if (broadBedWeight > 1.0e-3) {
            const float2 broadBed = evaluateSteppedStratigraphicLedgeOneDimensional(
                warpedElevationMeters, 14.0, effectiveVerticalFootprintMeters, 509u);
            strataSignal += 0.36 * broadBed.x * broadBedWeight;
            strataMineralChroma -= 0.45 * broadBed.x * broadBedWeight;
            strataLedgeSlope += 0.52 * broadBed.y * broadBedWeight;
        }
        const float luminanceBand = clamp(1.0 + 0.24 * strataSignal * strataWeight, 0.76, 1.24);
        const float chromaShift = clamp(strataMineralChroma * strataWeight, -1.0, 1.0);
        const float3 mineralTint = float3(1.0 + 0.032 * chromaShift, 1.0 + 0.006 * chromaShift, 1.0 - 0.038 * chromaShift);
        strataAlbedoMultiplier = luminanceBand * mineralTint;
        const float beddedFabricLedgeBoost =
            1.0 + 0.45 * max(geological.sedimentaryBeddingWeight,
                             evaluateBeddedRockFabricWeight(clampedGrainScale, surfaceOpticalChannels.x));
        strataLedgeSlope *= strataWeight * beddedFabricLedgeBoost * (1.0 - 0.45 * wetness);
    }

    const RockCleavageReliefSample cleavageRelief = evaluateExposedBedrockCleavageRelief(
        biasedVoxelCell, voxelFraction, surfaceNormalUnit, radialUpUnit, effectiveFootprintMeters,
        effectiveVerticalFootprintMeters, eyeDistanceMeters, float4(surfaceOpticalChannels.xyz, snowIceCover),
        clampedGrainScale, steepness, coarseNoiseValue, coarseNoiseGradient, mediumNoiseGradient, macroNoiseGradient,
        geological);
    const EvaporitePolygonSample evaporitePolygons = evaluateEvaporiteSaltPolygons(
        biasedVoxelCell, voxelFraction, effectiveFootprintMeters, eyeDistanceMeters, surfaceUpwardCosine,
        geological.evaporitePolygonsWeight, snowIceCover, wetness);
    combinedGradientChart += cleavageRelief.cleavageGradientChart + evaporitePolygons.ridgeGradientChart;
    unresolvedVariance += cleavageRelief.unresolvedCleavageVariance + evaporitePolygons.unresolvedVariance;

    const float grainAlbedoScale = clamp(1.0 + 0.16 * signedAlbedoNoise * (1.0 - 0.55 * snowIceCover), 0.84, 1.16);
    result.albedoTintMultiplier =
        grainAlbedoScale * strataAlbedoMultiplier * cleavageRelief.albedoMultiplier * evaporitePolygons.albedoMultiplier;
    result.unresolvedNormalVariance = unresolvedVariance;

    // Project chart-space analytical gradient and horizontal strata ledge derivative onto surface tangent plane.
    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = normalize(cross(eastTangentUnit, radialUpUnit));
    const float3 worldGradient =
        combinedGradientChart.x * eastTangentUnit + combinedGradientChart.y * radialUpUnit +
        combinedGradientChart.z * southTangentUnit;
    const float3 tangentGradient = worldGradient - surfaceNormalUnit * dot(worldGradient, surfaceNormalUnit);
    const float3 upTangent = radialUpUnit - surfaceNormalUnit * dot(radialUpUnit, surfaceNormalUnit);
    const float3 normalDelta = tangentGradient + upTangent * strataLedgeSlope;
    float3 perturbedNormal = normalize(surfaceNormalUnit - normalDelta);
    const float normalAlignment = dot(perturbedNormal, surfaceNormalUnit);
    if (normalAlignment < 0.35) {
        perturbedNormal = normalize(lerp(surfaceNormalUnit, perturbedNormal, 0.55));
    }
    const float normalDotView = dot(perturbedNormal, viewDirectionUnit);
    if (normalDotView < 0.02) {
        perturbedNormal = normalize(perturbedNormal + viewDirectionUnit * (0.02 - normalDotView));
    }
    result.perturbedNormalUnit = perturbedNormal;
    return result;
}

float3 resolveSolidSurfaceAlbedoWithMicroSnow(float3 baseSurfaceAlbedoRgb, SurfaceMicroReliefSample microRelief,
                                              inout float4 surfaceOpticalChannelsInOut, float waterWeight) {
    const float rawSnowIceCover = saturate(surfaceOpticalChannelsInOut.w);
    const float refinedSnowIceCover = saturate(microRelief.refinedSnowIceCover);
    const float deltaSnow = refinedSnowIceCover - rawSnowIceCover;
    float3 resolvedBaseAlbedoRgb = baseSurfaceAlbedoRgb;
    if (deltaSnow > 1.0e-4) {
        const float3 alpineSnowAlbedoRgb = float3(0.82, 0.85, 0.90);
        const float driftBlend = saturate(deltaSnow * 1.45);
        resolvedBaseAlbedoRgb = lerp(baseSurfaceAlbedoRgb, max(baseSurfaceAlbedoRgb, alpineSnowAlbedoRgb), driftBlend);
        surfaceOpticalChannelsInOut.x =
            lerp(surfaceOpticalChannelsInOut.x, min(surfaceOpticalChannelsInOut.x, 0.42), driftBlend);
    } else if (deltaSnow < -1.0e-4) {
        // Multiplicative, hue-preserving darkening for wind-scoured rock protruding through thin snow.
        const float scourBlend = saturate(-deltaSnow * 1.55);
        resolvedBaseAlbedoRgb = baseSurfaceAlbedoRgb * (1.0 - 0.36 * scourBlend);
        surfaceOpticalChannelsInOut.x =
            lerp(surfaceOpticalChannelsInOut.x, max(surfaceOpticalChannelsInOut.x, 0.84), scourBlend);
    }
    surfaceOpticalChannelsInOut.w = refinedSnowIceCover;
    return min(resolvedBaseAlbedoRgb * lerp(microRelief.albedoTintMultiplier, float3(1.0), waterWeight),
               float3(0.98, 0.98, 0.98));
}
