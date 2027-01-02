// Deferred opaque fluid (consolidated sea-ice & cooling molten crust) procedural micro-relief PBR shading (ZERO ddx/ddy).
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"
#include "surface-matter/SurfaceMatterClassTable.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
struct OpaqueFluidMicroReliefSample {
    float3 normalTiltChart;
    float cavityOcclusion;
    float albedoModulation;
    float sparkleSignal;
};

OpaqueFluidMicroReliefSample evaluateProceduralOpaqueFluidMicroRelief(
    float3 chartCoordinatesMeters, uint2 originCells, uint cellsPerMeterUnsigned, float eyeDistanceMeters
) {
    OpaqueFluidMicroReliefSample result = {float3(0.0, 0.0, 0.0), 1.0, 0.5, 0.0};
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
    const float reliefHeight = saturate(0.5 + 0.45 * combinedValue);
    result.normalTiltChart = -(coarseNoise.yzw * 0.24 + fineNoise.yzw * 0.32) * detailFade;
    result.cavityOcclusion = clamp(lerp(1.0, 0.58 + 0.42 * reliefHeight, detailFade), 0.28, 1.0);
    result.albedoModulation = saturate(0.5 + 0.36 * combinedValue * detailFade);
    result.sparkleSignal = smoothstep(0.42, 0.78, fineNoise.x) * fineFade;
    return result;
}

float3 evaluateDeferredOpaqueFluidRadiance(
    ResolvedSurfaceSample sample, PlanetSurfaceUniforms uniforms, float3 materialCoordinatesMeters,
    float3 macroNormalUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float3 directSolarIrradianceOverPi,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance,
    SurfaceFlashlightLightSample flashlightSample, float eyeDistanceMeters, float ambientOcclusion,
    out float emissionTemperatureKelvinOut, float3 screenSpaceMicroBounceIrradianceRgb = float3(0.0, 0.0, 0.0)
) {
    const float4 fluidParameters = unpackUnorm8x4Words(sample.word0.z);
    const float meltFraction = fluidParameters.y;
    const float iceCoverFraction = fluidParameters.z;
    const float coolingCrustSkinFraction = fluidParameters.w;
    const float bulkTemperatureKelvin = max(f16tof32(sample.word0.w & 0xFFFFu), 1.0);
    const float meltWeight = smoothstep(0.01, 0.16, meltFraction);
    const float iceWeight = iceCoverFraction * (1.0 - meltWeight);

    const OpaqueFluidMicroReliefSample microRelief = evaluateProceduralOpaqueFluidMicroRelief(
        materialCoordinatesMeters, uniforms.surfaceGrid.xy, uniforms.surfaceGrid.z, eyeDistanceMeters);
    const SurfaceMatterOpticalRow opaqueFluidRow =
        lookupSurfaceMatterOpticalRow(surfaceMatterClassMoltenSilicateCrust);
    const float3 baseSurfaceAlbedo =
        lerp(opaqueFluidRow.primaryLinearAlbedoRgb, opaqueFluidRow.secondaryLinearAlbedoRgb, iceWeight) *
        (1.0 + 0.32 * (microRelief.albedoModulation - 0.5));
    const float baseRoughness =
        lerp(lerp(opaqueFluidRow.primaryRoughness, 0.72, coolingCrustSkinFraction), opaqueFluidRow.secondaryRoughness,
             iceWeight);
    const float3 baseTangentTilt =
        microRelief.normalTiltChart - macroNormalUnit * dot(microRelief.normalTiltChart, macroNormalUnit);
    float3 baseShadingNormal = normalize(macroNormalUnit + baseTangentTilt * lerp(0.55, 0.30, iceWeight));
    const float baseNormalDotView = dot(baseShadingNormal, viewDirectionUnit);
    if (baseNormalDotView < 0.03) {
        baseShadingNormal = normalize(baseShadingNormal + viewDirectionUnit * (0.03 - baseNormalDotView));
    }

    emissionTemperatureKelvinOut = bulkTemperatureKelvin * meltWeight;
    return evaluateDielectricSolidSurfaceRadiance(
        baseSurfaceAlbedo, baseShadingNormal, macroNormalUnit, viewDirectionUnit,
        float4(baseRoughness, 0.0, 1.0 - iceWeight, iceWeight), 0.0, microRelief.sparkleSignal * iceWeight,
        diffuseSkyAndBounceIrradiance, sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, microRelief.cavityOcclusion,
        saturate(microRelief.cavityOcclusion * ambientOcclusion), 1.0, true, 0.0, 0.0,
        screenSpaceMicroBounceIrradianceRgb);
}
#endif
