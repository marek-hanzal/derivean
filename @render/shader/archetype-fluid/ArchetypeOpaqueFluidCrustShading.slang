// Procedural micro-relief and multi-scale molten silicate cooling-crust optical evaluation for opaque FluidChannel tiles.
// References: Planck (1901); Hon et al. (1994); Solomatov (2000); Pollack, Toon & Khare (1973); docs/credits.md.
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceFlashlight.slang"
#include "planet-surface/SurfaceMagmaCrustShading.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"

struct OpaqueFluidMicroReliefSample {
    float3 normalTiltChart;
    float height;
    float cavityOcclusion;
    float albedoModulation;
    float roughnessOffset;
    float sparkleSignal;
};

struct OpaqueFluidMoltenCrustResult {
    float3 reflectedRadianceRgb;
    float resolvedTemperatureKelvin;
    float activeBlendWeight;
};

OpaqueFluidMicroReliefSample evaluateProceduralOpaqueFluidMicroRelief(
    float3 chartCoordinatesMeters, uint2 originCells, uint cellsPerMeterUnsigned, float eyeDistanceMeters
) {
    OpaqueFluidMicroReliefSample result = {float3(0.0, 0.0, 0.0), 0.5, 1.0, 0.5, 0.5, 0.0};
    const float detailFade = 1.0 - smoothstep(24.0, 140.0, eyeDistanceMeters);
    if (detailFade <= 1.0e-3) {
        return result;
    }
    const float cellsPerMeter = max(float(cellsPerMeterUnsigned), 1.0);
    const float3 voxelCoordinates = chartCoordinatesMeters * cellsPerMeter;
    const float3 voxelFloor = floor(voxelCoordinates);
    const float3 voxelFraction = voxelCoordinates - voxelFloor;
    const uint3 biasedCell = uint3(originCells.x, 0u, originCells.y) + asuint(int3(voxelFloor)) +
                             uint3(0x40000000u, 0x20000000u, 0x40000000u);

    const float4 coarseNoise =
        evaluateRebaseInvariantOctaveThreeDimensional(biasedCell, voxelFraction, 1u, 3u, uint3(137u, 271u, 523u));
    const float fineFade = (1.0 - smoothstep(10.0, 48.0, eyeDistanceMeters)) * detailFade;
    float4 fineNoise = float4(0.0, 0.0, 0.0, 0.0);
    if (fineFade > 1.0e-3) {
        fineNoise = evaluateRebaseInvariantOctaveThreeDimensional(
            biasedCell, voxelFraction, 1u, 1u, uint3(619u, 313u, 881u)) * fineFade;
    }

    const float combinedValue = 0.62 * coarseNoise.x + 0.38 * fineNoise.x;
    result.normalTiltChart = -(coarseNoise.yzw * 0.24 + fineNoise.yzw * 0.32) * detailFade;
    result.height = saturate(0.5 + 0.45 * combinedValue);
    result.cavityOcclusion = clamp(lerp(1.0, 0.58 + 0.42 * result.height, detailFade), 0.28, 1.0);
    result.albedoModulation = saturate(0.5 + 0.36 * combinedValue * detailFade);
    result.roughnessOffset = saturate(0.5 - 0.32 * combinedValue * detailFade);
    result.sparkleSignal = smoothstep(0.42, 0.78, fineNoise.x) * fineFade;
    return result;
}

OpaqueFluidMoltenCrustResult evaluateOpaqueFluidMoltenCrustShading(
    MagmaCrustShaderUniforms magmaCrustUniforms, float meltWeight, float bulkTemperatureKelvin,
    float3 chilledSilicateAlbedo, float3 chartCoordinatesMeters, float3 materialDerivativeX,
    float3 materialDerivativeY, float3 macroNormal, float3 radialUp, float3 viewDirectionUnit,
    float3 sunDirection, float3 directSolarIrradianceOverPi, float3 moonDirectionUnit,
    float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance,
    SurfaceFlashlightLightSample flashlightSample, float3 chartEastWorld, float3 chartUpWorld,
    float3 chartSouthWorld, float eyeDistanceMeters, float screenSpaceOcclusion,
    OpaqueFluidMicroReliefSample microRelief
) {
    OpaqueFluidMoltenCrustResult output = {float3(0.0, 0.0, 0.0), bulkTemperatureKelvin, 0.0};
    if (meltWeight <= 1.0e-3 || magmaCrustUniforms.stateParameters.x <= 0.5) {
        return output;
    }
    const float solidusKelvin = magmaCrustUniforms.stateParameters.z;
    const float thermalActivation = smoothstep(solidusKelvin, solidusKelvin + 80.0, bulkTemperatureKelvin);
    const float activeWeight = meltWeight * thermalActivation;
    if (activeWeight <= 1.0e-3) {
        return output;
    }

    const float horizontalFootprint = max(length(materialDerivativeX.xz), length(materialDerivativeY.xz));
    const float minorFootprint = min(length(materialDerivativeX), length(materialDerivativeY));
    const float visibilityFootprint = clamp(sqrt(max(minorFootprint * horizontalFootprint, 1.0e-6)), 0.01, 64.0);
    const float3 deltaWorldMeters = evaluateMagmaSurfaceChartDeltaWorld(
        magmaCrustUniforms, chartCoordinatesMeters.xz, chartEastWorld, chartUpWorld, chartSouthWorld);
    const GpuMagmaCrustFieldSample field = evaluateGpuMagmaCrustField(
        magmaCrustUniforms, deltaWorldMeters, chartEastWorld, chartUpWorld, chartSouthWorld, materialDerivativeX,
        materialDerivativeY, bulkTemperatureKelvin, visibilityFootprint, eyeDistanceMeters);

    const float liquidExposure = max(field.combinedRiftFactor, field.combinedFounderingFraction);
    const float solidCrustMask = (1.0 - smoothstep(0.16, 0.68, liquidExposure)) * (1.0 - field.meltoutFraction);
    const float baseTemperatureKelvin = clamp(field.surfaceTemperatureKelvin, field.crustFloorKelvin, bulkTemperatureKelvin);
    const float fineFade = 1.0 - smoothstep(14.0, 64.0, eyeDistanceMeters);
    const MagmaMoltenConvectionSample convection = evaluateMagmaMoltenConvection(
        magmaCrustUniforms.scales[0], deltaWorldMeters, chartEastWorld, chartUpWorld, chartSouthWorld, radialUp,
        magmaCrustUniforms.stateParameters.y, visibilityFootprint, eyeDistanceMeters, liquidExposure,
        solidCrustMask, field.nearRiftEmberProximity, field.combinedSlabAgeUnit, microRelief.height,
        microRelief.cavityOcclusion, field.baseRiftPeakKelvin, field.incandescentRiftKelvin,
        field.crustFloorKelvin, baseTemperatureKelvin, field.meltoutFraction, fineFade);

    const float3 rawRimChart = float3(
        dot(field.rimNormalPerturbationWorld, chartEastWorld),
        dot(field.rimNormalPerturbationWorld, chartUpWorld),
        dot(field.rimNormalPerturbationWorld, chartSouthWorld));
    const float3 rimTilt =
        (rawRimChart - radialUp * dot(rawRimChart, radialUp)) * (solidCrustMask * field.detailVisibility);
    const float3 moltenTilt =
        (convection.moltenNormalTiltChart - radialUp * dot(convection.moltenNormalTiltChart, radialUp)) *
        (1.0 - solidCrustMask);
    const float3 combinedTilt = microRelief.normalTiltChart * (1.15 * solidCrustMask) + moltenTilt + rimTilt;
    const float3 tangentTilt = combinedTilt - macroNormal * dot(combinedTilt, macroNormal);
    const float tiltLength = length(tangentTilt);
    const float3 boundedTilt = tiltLength > 1.0e-5
        ? tangentTilt * (1.50 * rsqrt(1.50 * 1.50 + tiltLength * tiltLength))
        : float3(0.0, 0.0, 0.0);
    float3 crustNormal = normalize(macroNormal + boundedTilt);
    const float crustNormalDotView = dot(crustNormal, viewDirectionUnit);
    if (crustNormalDotView < 0.03) {
        crustNormal = normalize(crustNormal + viewDirectionUnit * (0.03 - crustNormalDotView));
    }

    const float3 resolvedCrustAlbedo = lerp(
        chilledSilicateAlbedo * convection.moltenAlbedoScale,
        chilledSilicateAlbedo * (1.0 + 0.65 * (microRelief.albedoModulation - 0.5)), solidCrustMask);
    const float resolvedCrustRoughness = lerp(
        convection.moltenRoughness,
        clamp(0.42 + 0.40 * (microRelief.roughnessOffset - 0.5), 0.22, 0.88), solidCrustMask);
    const float cavityOcclusion = lerp(1.0, microRelief.cavityOcclusion, solidCrustMask);
    float3 moltenReflected = evaluateDielectricSolidSurfaceRadiance(
        resolvedCrustAlbedo, crustNormal, macroNormal, viewDirectionUnit,
        float4(resolvedCrustRoughness, 0.0, solidCrustMask, 0.0), 0.0, 0.0, diffuseSkyAndBounceIrradiance,
        sunDirection, directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi,
        flashlightSample, cavityOcclusion, saturate(cavityOcclusion * screenSpaceOcclusion), 1.0, true, 0.0);

    const float totalFissureExposure = min(field.fissureTotalSolidAngle, 1.35) * field.detailVisibility * solidCrustMask;
    if (totalFissureExposure > 1.0e-3) {
        const float3 fissureRadiance = resolveSurfaceEmissionRadiance(
            min(field.incandescentRiftKelvin, bulkTemperatureKelvin), float4(0.0, 0.0, 0.0, 0.0));
        const float3 rawFluxChart = float3(
            dot(field.fissureFluxVectorWorld, chartEastWorld),
            dot(field.fissureFluxVectorWorld, chartUpWorld),
            dot(field.fissureFluxVectorWorld, chartSouthWorld));
        const float3 fluxTangent = rawFluxChart - radialUp * dot(rawFluxChart, radialUp);
        const float rawFluxLength = length(fluxTangent);
        const float fluxMagnitude =
            (rawFluxLength / (1.0 + 0.45 * rawFluxLength)) * field.detailVisibility * solidCrustMask;
        if (fluxMagnitude > 1.0e-4) {
            const float3 fluxDirectionUnit = fluxTangent / max(rawFluxLength, 1.0e-5);
            const float microfacetAlpha = clamp(resolvedCrustRoughness * resolvedCrustRoughness, 0.055, 0.88);
            const float specularCoherence = 1.0 - smoothstep(0.22, 0.78, resolvedCrustRoughness);
            float3 fissureDiffuse = float3(0.0, 0.0, 0.0);
            float3 fissureSpecular = float3(0.0, 0.0, 0.0);
            accumulateDielectricSolidDirectLight(
                crustNormal, macroNormal, viewDirectionUnit, fluxDirectionUnit,
                fissureRadiance * (0.58 * fluxMagnitude), microfacetAlpha, 0.08, 0.044, specularCoherence,
                cavityOcclusion, 1.0, 1.05, fissureDiffuse, fissureSpecular);
            moltenReflected += resolvedCrustAlbedo * fissureDiffuse + fissureSpecular * 0.92;
        }
        const float overheadBounce = max(totalFissureExposure - 0.50 * fluxMagnitude, 0.0);
        moltenReflected += resolvedCrustAlbedo * fissureRadiance * (0.24 * overheadBounce * cavityOcclusion);
    }

    output.reflectedRadianceRgb = moltenReflected;
    output.resolvedTemperatureKelvin = convection.resolvedTemperatureKelvin;
    output.activeBlendWeight = activeWeight;
    return output;
}
