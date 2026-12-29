#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCascadeShadowSampling.slang"
#include "planet-surface/SurfaceMagmaCrustField.slang"
#include "planet-surface/SurfaceMagmaCrustUniforms.slang"
#include "stratigraphic-shell/StratigraphicShellRaymarch.slang"
#include "three-band-terrain/BreaklineMeshletCommon.slang"
#include "three-band-terrain/ThreeBandSurfaceShading.slang"

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t9, space2) : register(s9, space2);

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b2, space3);
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms : register(b3, space3);
ByteAddressBuffer stratigraphicShellBlocks : register(t10, space2);

CompiledStratigraphicShellBlock loadStratigraphicShellBlock(uint blockIndex) {
    return stratigraphicShellBlocks.Load<CompiledStratigraphicShellBlock>(blockIndex * 896u);
}
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
ConstantBuffer<MagmaCrustShaderUniforms> magmaCrustUniforms;
StructuredBuffer<CompiledStratigraphicShellBlock> stratigraphicShellBlocks;

CompiledStratigraphicShellBlock loadStratigraphicShellBlock(uint blockIndex) {
    return stratigraphicShellBlocks[blockIndex];
}
#endif

// Band B (1,024..60,000 m) breakline-aligned meshlet shading with optional Policarpo et al. (2005) Stratigraphic
// Shell Raymarching, procedural multi-scale chilled magma-crust emission, and raw grey Fallback parity.
[shader("fragment")]
float4 fragmentMain(BreaklineMeshletVertexOutput input) : SV_Target {
    const float3 materialDerivativeX = ddx(input.materialCoordinatesMeters);
    const float3 materialDerivativeY = ddy(input.materialCoordinatesMeters);

    const float3 radialUp = normalize(input.planetCenteredPosition);
    const float3 macroCurvedNormal = normalize(input.worldCurvedNormal);
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = input.planetCenteredPosition * planetRadiusMeters;
    const float2 chartPositionMeters = input.materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = input.materialCoordinatesMeters.y;
    const float eyeDistanceMeters = length(input.surfaceOffsetFromEyeMeters);
    const float3 viewDirectionUnit = -input.surfaceOffsetFromEyeMeters / max(eyeDistanceMeters, 1.0e-5);

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, input.planetCenteredPosition, radialUp);
    const float3 sunDirection = solarContext.sunDirectionUnit;

    float3 shadingNormal = macroCurvedNormal;
    float3 resolvedAlbedo = input.linearAlbedoAndSteepShellWeight.xyz;
    float resolvedRoughness = input.opticalChannelsAndTemperature.x;
    const float resolvedWetness = input.opticalChannelsAndTemperature.y;
    float overhangSelfShadowVisibility = 1.0;

    const float steepShellWeight = saturate(input.linearAlbedoAndSteepShellWeight.w);
    if (input.shellBlockIndex != 0xFFFFFFFFu && steepShellWeight > 0.01 &&
        eyeDistanceMeters > canonicalBandAMaximumDistanceMeters &&
        eyeDistanceMeters < canonicalBandBMaximumDistanceMeters) {
        const CompiledStratigraphicShellBlock shellBlock = loadStratigraphicShellBlock(input.shellBlockIndex);
        if (shellBlock.horizonCount > 0u) {
            const float3 eastTangentUnit = normalize(input.tangentEastUnit);
            const float3 southTangentUnit = normalize(input.tangentSouthUnit);
            const float3 inwardViewWorld = -viewDirectionUnit;
            const float3 chartViewRayUnit = normalize(float3(
                dot(inwardViewWorld, eastTangentUnit), dot(inwardViewWorld, radialUp),
                dot(inwardViewWorld, southTangentUnit)));
            const float3 chartLightUnit = normalize(float3(
                dot(sunDirection, eastTangentUnit), dot(sunDirection, radialUp),
                dot(sunDirection, southTangentUnit)));
            const StratigraphicShellRaymarchResult shellResult = evaluateStratigraphicShellRaymarch(
                shellBlock, input.materialCoordinatesMeters, normalize(input.chartUnitNormal), chartViewRayUnit,
                chartLightUnit, eyeDistanceMeters, 6u, 5u, 6u);
            const float effectiveWeight = steepShellWeight * shellResult.shellFadeWeight;
            if (shellResult.hitValid != 0u && effectiveWeight > 1.0e-4) {
                const float3 shellNormalChart = normalize(shellResult.surfaceNormalAndShadowVisibility.xyz);
                const float3 shellNormalCurved = normalize(
                    shellNormalChart.x * eastTangentUnit + shellNormalChart.y * radialUp +
                    shellNormalChart.z * southTangentUnit);
                shadingNormal = normalize(lerp(macroCurvedNormal, shellNormalCurved, effectiveWeight));
                overhangSelfShadowVisibility = lerp(1.0, shellResult.surfaceNormalAndShadowVisibility.w, effectiveWeight);
                resolvedAlbedo = lerp(resolvedAlbedo, shellResult.effectiveAlbedoAndRoughness.xyz, 0.75 * effectiveWeight);
                resolvedRoughness = lerp(resolvedRoughness, shellResult.effectiveAlbedoAndRoughness.w, effectiveWeight);
            }
        }
    }

    const float clipmapOuterFadeWeight = computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;

    float directSolarVisibility =
        solarContext.horizonFraction * solarContext.solarEclipseVisibility * overhangSelfShadowVisibility;
    if (directSolarVisibility > 0.0 && dot(shadingNormal, sunDirection) > -0.06) {
        directSolarVisibility *= evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, surfaceElevationMeters,
            surfaceElevationMeters, radialUp, input.surfaceOffsetFromEyeMeters, shadingNormal, sunDirection,
            input.clipPosition.xy, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
    }

    const float sunlight = directSolarVisibility * saturate(dot(shadingNormal, sunDirection));
    const float3 directLunarLightTint = evaluateSurfaceLunarLightTintRgb(
        uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    float3 unusedDirectMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUp,
        input.surfaceOffsetFromEyeMeters, shadingNormal, input.clipPosition.xy, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, atmospherePressureScale, 1.0,
        0.0, sunlight, directLunarLightTint, moonDirectionUnit, unusedDirectMoonTransmittance);

    float resolvedTemperatureKelvin = input.opticalChannelsAndTemperature.w;
    const float moltenPlateWeight = saturate(input.moltenPlateFlag);
    if (magmaCrustUniforms.stateParameters.x > 0.5 && moltenPlateWeight > 1.0e-3) {
        const float magmaRadiusMeters = max(magmaCrustUniforms.anchorSurfaceChartAndRadius.w, 10000.0);
        const float2 scaledChart = chartPositionMeters / magmaRadiusMeters;
        const float squaredOffset = dot(scaledChart, scaledChart);
        const float lengthFactor = sqrt(1.0 + squaredOffset);
        const float inverseLengthFactor = 1.0 / lengthFactor;
        const float3 fragmentSurfaceChart = float3(
            chartPositionMeters.x * inverseLengthFactor,
            -magmaRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
            chartPositionMeters.y * inverseLengthFactor);
        const float3 deltaSurfaceChart = fragmentSurfaceChart - magmaCrustUniforms.anchorSurfaceChartAndRadius.xyz;
        const float3 deltaWorldMeters =
            deltaSurfaceChart.x * uniforms.chartEastWorldAndReserved.xyz +
            deltaSurfaceChart.y * uniforms.chartUpWorldAndReserved.xyz +
            deltaSurfaceChart.z * uniforms.chartSouthWorldAndReserved.xyz;
        const float horizontalFootprintMeters =
            max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 1.0e-3);
        const float visibilityFootprintMeters = clamp(horizontalFootprintMeters, 0.05, 512.0);
        const GpuMagmaCrustFieldSample magmaField = evaluateGpuMagmaCrustField(
            magmaCrustUniforms, deltaWorldMeters, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, materialDerivativeX,
            materialDerivativeY, max(resolvedTemperatureKelvin, magmaCrustUniforms.stateParameters.z + 50.0),
            visibilityFootprintMeters, eyeDistanceMeters);
        const float liquidExposure = max(magmaField.combinedRiftFactor, magmaField.combinedFounderingFraction);
        const float solidCrustMask = (1.0 - smoothstep(0.16, 0.68, liquidExposure)) * (1.0 - magmaField.meltoutFraction);
        resolvedAlbedo = lerp(resolvedAlbedo, lerp(float3(0.05, 0.04, 0.035), float3(0.025, 0.024, 0.024), solidCrustMask),
                              moltenPlateWeight);
        resolvedRoughness = lerp(resolvedRoughness, lerp(0.32, 0.58, solidCrustMask), moltenPlateWeight);
        resolvedTemperatureKelvin =
            lerp(resolvedTemperatureKelvin, magmaField.surfaceTemperatureKelvin, moltenPlateWeight);
    }

    const float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);
    const float4 resolvedOpticalChannels =
        float4(resolvedRoughness, resolvedWetness, steepShellWeight, input.opticalChannelsAndTemperature.z);
    return evaluateThreeBandShadedSurfaceOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, uniforms,
        resolvedAlbedo, shadingNormal, macroCurvedNormal, radialUp, surfacePointMeters,
        input.surfaceOffsetFromEyeMeters, chartPositionMeters, input.clipPosition.xy, planetRadiusMeters,
        resolvedOpticalChannels, resolvedTemperatureKelvin, directSolarVisibility,
        solarContext.horizonFraction, solarContext.solarEclipseVisibility, sunDirection, moonDirectionUnit,
        directMoonIrradianceOverPi, screenSpaceOcclusion, clipmapOuterFadeWeight, baseClipmapRingIndex);
}
