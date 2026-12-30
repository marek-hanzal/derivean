// Cohesion note (367 lines): Single Fullscreen Deferred Surface Shading Pass shared across two specialized PSOs
// (DeferredSurfaceShadingFastFroxel.frag.slang and DeferredSurfaceShadingFull.frag.slang).
// Evaluates PBR, triplanar microstructure, #604 weathering, capillary wetness, 4-cascade shadows, 18-step clipmap
// horizon shadows, clipmap GI bounce, GTAO, and froxel aerial perspective EXACTLY ONCE per visible opaque pixel
// (ZERO fragment overdraw, ZERO ddx/ddy) and exports unified reversed-Z depth via SV_Depth.
#pragma once

#include "planet-surface/SurfaceFragmentLightingCommon.slang"
#include "sparse-sdf/SparseSdfRaymarchCommon.slang"
#include "visibility-buffer/DeferredSurfaceChannelShading.slang"
#include "visibility-buffer/DeferredTerrainMatterShading.slang"

#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> uniforms : register(b0, space3);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b1, space3);
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms : register(b2, space3);
ByteAddressBuffer visibilityDepthBuffer : register(t12, space2);
ByteAddressBuffer resolvedSurfaceBuffer : register(t13, space2);
ByteAddressBuffer sparseSdfGridStateBuffer : register(t14, space2);
#else
ConstantBuffer<PlanetSurfaceUniforms> uniforms;
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
ConstantBuffer<CascadeShadowShaderUniforms> cascadeShadowUniforms;
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
StructuredBuffer<SparseSdfGridUniforms> sparseSdfGridStateBuffer;
#endif
#else
#include "planet-surface/SurfaceFragmentUniformBindings.slang"

[[vk::binding(3, 2)]] Sampler3D volumetricCloudShapeTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler3D volumetricCloudDetailTexture : register(t4, space2) : register(s4, space2);

#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t12, space2);
ByteAddressBuffer resolvedSurfaceBuffer : register(t13, space2);
ByteAddressBuffer sparseSdfGridStateBuffer : register(t14, space2);
#else
StructuredBuffer<uint> visibilityDepthBuffer;
StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
StructuredBuffer<SparseSdfGridUniforms> sparseSdfGridStateBuffer;
#endif
#endif

[[vk::binding(5, 2)]] Sampler3D aerialPerspectiveInscatterTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler3D aerialPerspectiveOpticalDepthTexture : register(t6, space2) : register(s6, space2);
[[vk::binding(7, 2)]] Sampler2D atmosphereDirectTransmittanceTexture : register(t7, space2) : register(s7, space2);
[[vk::binding(8, 2)]] Sampler2DArray cascadeShadowDepthArray : register(t8, space2) : register(s8, space2);
[[vk::binding(9, 2)]] Sampler2D screenSpaceAmbientOcclusionTexture : register(t9, space2) : register(s9, space2);
[[vk::binding(10, 2)]] Sampler3D sparseSdfBrickAtlas : register(t10, space2) : register(s10, space2);
[[vk::binding(11, 2)]] Texture3D<uint> sparseSdfIndirectionClipmap : register(t11, space2);

struct DeferredFullscreenFragmentInput {
    float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
};

struct DeferredSurfaceShadingOutput {
    float4 color : SV_Target;
    float depth : SV_Depth;
};

uint loadDeferredVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

ResolvedSurfaceSample loadDeferredResolvedSurfaceSample(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load<ResolvedSurfaceSample>(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex];
#endif
}

SparseSdfGridUniforms loadDeferredSparseSdfGridUniforms() {
#ifdef DERIVEAN_DXIL
    return sparseSdfGridStateBuffer.Load<SparseSdfGridUniforms>(0u);
#else
    return sparseSdfGridStateBuffer[0u];
#endif
}

[shader("fragment")]
DeferredSurfaceShadingOutput fragmentMain(DeferredFullscreenFragmentInput input) {
    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    if (pixelCoordinate.x >= input.targetDimensions.x || pixelCoordinate.y >= input.targetDimensions.y) {
        discard;
    }
    const uint pixelLinearIndex = pixelCoordinate.y * input.targetDimensions.x + pixelCoordinate.x;
    const uint depthBits = loadDeferredVisibilityDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        discard;
    }
    const ResolvedSurfaceSample sample = loadDeferredResolvedSurfaceSample(pixelLinearIndex);
    const uint channelIdentifier = unpackResolvedSampleChannelIdentifier(sample.word0.w);
    if (channelIdentifier == visibilityChannelEmptySky) {
        discard;
    }

    const float deviceDepth = asfloat(depthBits);
    const float linearViewDepthMeters = convertVisibilityDepthToLinearMeters(
        deviceDepth, input.nearAndFarPlanesMeters.x, input.nearAndFarPlanesMeters.y);
    const float3 surfaceOffsetFromEyeMeters = input.eyeRelativeRay * linearViewDepthMeters;
    const float planetRadiusMeters = max(uniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = surfaceOffsetFromEyeMeters + uniforms.localObserverAndSolarRadiusRadians.xyz;
    const float surfaceRadiusMeters = max(length(surfacePointMeters), 1.0);
    const float3 radialUpUnit = surfacePointMeters / surfaceRadiusMeters;
    const float3 planetCenteredPosition = surfacePointMeters / planetRadiusMeters;
    const float3 surfaceNormalUnit = unpackOctahedralUnitNormalSnorm16(sample.word0.x);
    const float3 materialCoordinatesMeters =
        reconstructChartCoordinatesFromEyeRelative(surfaceOffsetFromEyeMeters, uniforms.eyeMetersAndRadius);
    const float2 chartPositionMeters = materialCoordinatesMeters.xz;
    const float surfaceElevationMeters = materialCoordinatesMeters.y;
    const float eyeDistanceMeters = max(length(surfaceOffsetFromEyeMeters), 1.0e-5);
    const float3 viewDirectionUnit = -surfaceOffsetFromEyeMeters / eyeDistanceMeters;

    const bool isThreeDimensionalSurfel = channelIdentifier == visibilityChannelThreeDimensionalSurfel;
    const bool isDynamicVoxel = channelIdentifier == visibilityChannelDynamicSurfaceVoxel;
    const bool isVegetationTuft = isThreeDimensionalSurfel && (((sample.word0.z >> 24u) & 0xFFu) > 127u);
    const float clipmapOuterFadeWeight =
        isDynamicVoxel ? 0.0 : computeClipmapOuterFadeWeight(uniforms.surfaceClipmap, chartPositionMeters);
    const int baseClipmapRingIndex =
        clipmapOuterFadeWeight > 0.0 ? resolveBaseClipmapRing(uniforms.surfaceClipmap, chartPositionMeters) : 4;
    const float horizonShadowStartDistanceMeters = cascadeShadowUniforms.activeAndBlendParameters.x > 0.5 ? 24.0 : 0.0;
    const float atmospherePressureScale = uniforms.solarIrradianceAndLightingOptions.z;
    const float3 shadowEvaluationNormalUnit = isVegetationTuft ? radialUpUnit : surfaceNormalUnit;

    const SurfaceSolarEclipseContext solarContext =
        evaluateSurfaceSolarEclipseContext(uniforms, planetCenteredPosition, radialUpUnit);
    const float3 sunDirectionUnit = solarContext.sunDirectionUnit;
    const float horizonFraction = solarContext.horizonFraction;
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    const float solarEclipseVisibility = 1.0;
#else
    const float solarEclipseVisibility = solarContext.solarEclipseVisibility;
#endif
    const float rawSolarFacing = dot(surfaceNormalUnit, sunDirectionUnit);
    const SparseSdfGridUniforms sparseSdfGrid = loadDeferredSparseSdfGridUniforms();
    const bool sparseSdfConeActive =
        (sparseSdfGrid.clipmapDimensionsAndCounts.w & 1u) != 0u && eyeDistanceMeters < 125.0;
    const float3 localEastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 localSouthTangentUnit = cross(localEastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, localEastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, localSouthTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, localEastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, localSouthTangentUnit));

    float directSolarVisibility = horizonFraction * solarEclipseVisibility;
    if (directSolarVisibility > 0.0 && (rawSolarFacing > -0.06 || isVegetationTuft)) {
        // For Band A Sparse SDF & 3D Surfel pixels, bias the 2.5D macro cascade shadow query slightly outward along
        // up+sun so coarse heightfield triangles never self-shadow 3D-carved recesses/overhangs/crevasses, while tall
        // distant ridges (>5 m) still cast full 4.8 km macro shadows and 3D SDF cone tracing supplies exact 0..64 m shadows!
        const bool isSparseSdfOrSurfelSurface =
            channelIdentifier == visibilityChannelSparseSignedDistanceField || isThreeDimensionalSurfel;
        const float macroCascadeBiasMeters = (isSparseSdfOrSurfelSurface && sparseSdfConeActive) ? 2.5 : 0.0;
        const float3 macroShadowSurfaceOffset =
            surfaceOffsetFromEyeMeters + (radialUpUnit + sunDirectionUnit) * macroCascadeBiasMeters;
        const float macroShadowElevationMeters = surfaceElevationMeters + macroCascadeBiasMeters;
        float directionalShadowVisibility = evaluateSurfaceDirectionalShadowVisibility(
            cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, macroShadowElevationMeters,
            macroShadowElevationMeters, radialUpUnit, macroShadowSurfaceOffset, shadowEvaluationNormalUnit,
            sunDirectionUnit, input.clipPosition.xy, planetRadiusMeters, uniforms.localObserverAndSolarRadiusRadians.w,
            clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, 1.0,
            atmospherePressureScale);
        if (sparseSdfConeActive && directionalShadowVisibility > 1.0e-3) {
            const float sdfSoftShadowVisibility = evaluateSparseSdfConeSoftShadow(
                sparseSdfGrid, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, materialCoordinatesMeters,
                surfaceNormalChartUnit, sunDirectionChartUnit, eyeDistanceMeters);
            directionalShadowVisibility = min(directionalShadowVisibility, sdfSoftShadowVisibility);
        }
        directSolarVisibility *= directionalShadowVisibility;
    }
    const float sunlight = directSolarVisibility * saturate(rawSolarFacing);
    const float atmosphericPresence = smoothstep(0.0, 0.25, atmospherePressureScale);
    const float3 directLunarLightTint =
        evaluateSurfaceLunarLightTintRgb(uniforms.cascadeAnchorSurfacePointAndReserved.w, atmospherePressureScale);
    float3 moonDirectionUnit = float3(0.0, 1.0, 0.0);
    const float lunarIrradianceScale = uniforms.localMoonDirectionAndIrradianceScale.w;
    const float surfaceAltitudeMeters = max(0.0, surfaceRadiusMeters - planetRadiusMeters);
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    float3 directMoonIrradianceOverPi = float3(0.0, 0.0, 0.0);
    const float moonDirectionLength = length(uniforms.localMoonDirectionAndIrradianceScale.xyz);
    if (lunarIrradianceScale > 1.0e-5 && moonDirectionLength > 1.0e-5) {
        moonDirectionUnit = uniforms.localMoonDirectionAndIrradianceScale.xyz / moonDirectionLength;
        float directMoonVisibility = smoothstep(-0.02, 0.04, dot(radialUpUnit, moonDirectionUnit));
        if (directMoonVisibility > 0.0 && dot(surfaceNormalUnit, moonDirectionUnit) > -0.06 && sunlight < 0.05) {
            directMoonVisibility *= evaluateSurfaceDirectionalShadowVisibility(
                cascadeShadowDepthArray, cascadeShadowUniforms, uniforms, chartPositionMeters, surfaceElevationMeters,
                surfaceElevationMeters, radialUpUnit, surfaceOffsetFromEyeMeters, surfaceNormalUnit, moonDirectionUnit,
                input.clipPosition.xy, planetRadiusMeters, 0.0085, clipmapOuterFadeWeight, baseClipmapRingIndex,
                horizonShadowStartDistanceMeters, 2.0, atmospherePressureScale);
        }
        if (directMoonVisibility > 0.0) {
            const float3 moonTransmittance = atmospherePressureScale > 0.0
                ? sampleAtmosphereDirectTransmittanceLookup(
                      atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters,
                      clamp(dot(radialUpUnit, moonDirectionUnit), -1.0, 1.0), planetRadiusMeters,
                      uniforms.solarIrradianceAndLightingOptions.w)
                : float3(1.0, 1.0, 1.0);
            directMoonIrradianceOverPi =
                directLunarLightTint * moonTransmittance * (directMoonVisibility * lunarIrradianceScale);
        }
    }
#else
    float3 unusedDirectMoonTransmittance = float3(-1.0, -1.0, -1.0);
    const float3 directMoonIrradianceOverPi = evaluateSurfaceDirectMoonLighting(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, cascadeShadowDepthArray, cascadeShadowUniforms,
        uniforms, surfacePointMeters, chartPositionMeters, surfaceElevationMeters, surfaceElevationMeters, radialUpUnit,
        surfaceOffsetFromEyeMeters, surfaceNormalUnit, input.clipPosition.xy, planetRadiusMeters,
        clipmapOuterFadeWeight, baseClipmapRingIndex, horizonShadowStartDistanceMeters, atmospherePressureScale, 1.0,
        0.0, sunlight, directLunarLightTint, moonDirectionUnit, unusedDirectMoonTransmittance);
#endif

    float terrainSkyVisibility = 1.0;
    float3 unifiedBounceIrradiance = float3(0.0, 0.0, 0.0);
    if (!isDynamicVoxel && clipmapOuterFadeWeight > 0.0) {
        samplePreintegratedTerrainOcclusionAndBounce(
            uniforms.surfaceClipmap, chartPositionMeters, radialUpUnit, surfaceNormalUnit, clipmapOuterFadeWeight,
            baseClipmapRingIndex, terrainSkyVisibility, unifiedBounceIrradiance);
    }

    const float upwardFacing = 0.5 + 0.5 * dot(surfaceNormalUnit, radialUpUnit);
    const float effectiveAmbientOcclusion = isDynamicVoxel ? 1.0 : lerp(0.18, 1.0, terrainSkyVisibility);
    const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);
    const float solarElevationFactor = smoothstep(-0.14, 0.22, solarZenithCosine) * solarEclipseVisibility;
    const float baseAmbientIrradiance = (0.020 + 0.016 * upwardFacing) * effectiveAmbientOcclusion *
                                        lerp(1.0, 0.22, atmosphericPresence * solarElevationFactor);
    const float daylightSkyDomeIrradiance =
        0.020 * (1.0 - atmosphericPresence) * horizonFraction * uniforms.solarIrradianceAndLightingOptions.x *
        effectiveAmbientOcclusion;
    const float horizonSkyVisibility = terrainSkyVisibility * terrainSkyVisibility;
    float3 directSunTransmittance = float3(1.0, 1.0, 1.0);
    float3 atmosphericSkyDomeBoost = float3(0.0, 0.0, 0.0);
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    if (atmospherePressureScale > 0.0) {
        directSunTransmittance = sampleAtmosphereDirectTransmittanceLookup(
            atmosphereDirectTransmittanceTexture, surfaceAltitudeMeters, solarZenithCosine, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w);
        const float3 atmosphericSkyDomeTint = evaluateSurfaceAtmosphericSkyDomeTintFromTransmittance(
            surfacePointMeters, surfaceNormalUnit, sunDirectionUnit, planetRadiusMeters,
            uniforms.solarIrradianceAndLightingOptions.w, uniforms.atmosphericOptics, horizonSkyVisibility,
            directSunTransmittance, atmosphereLookupUniforms.normalizedAfterglowAndReserved.xyz);
        atmosphericSkyDomeBoost =
            atmosphericSkyDomeTint * (uniforms.atmosphericOptics.absorptionOpticalDepthAndSkyIrradianceBoost.w *
                                      solarElevationFactor * uniforms.solarIrradianceAndLightingOptions.x *
                                      effectiveAmbientOcclusion) +
            evaluateThermalSkyDomeAmbient(uniforms.atmosphericOptics) * effectiveAmbientOcclusion;
    }
#else
    evaluateSurfaceAtmosphericDirectAndSkyIrradianceWithLookup(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfacePointMeters, surfaceNormalUnit,
        sunDirectionUnit, planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
        uniforms.localObserverAndSolarRadiusRadians.w, uniforms.solarIrradianceAndLightingOptions.x,
        solarElevationFactor, horizonSkyVisibility, effectiveAmbientOcclusion, uniforms.atmosphericOptics,
        directSunTransmittance, atmosphericSkyDomeBoost);
#endif
    const float3 diffuseSkyAndBounceIrradiance =
        float3(baseAmbientIrradiance + daylightSkyDomeIrradiance) + atmosphericSkyDomeBoost + unifiedBounceIrradiance;
    const float3 directSolarIrradianceOverPi = directSunTransmittance *
        (referenceSolarIrradianceOverPi * directSolarVisibility * uniforms.solarIrradianceAndLightingOptions.x);
    const SurfaceFlashlightLightSample flashlightSample = evaluateSurfaceFlashlightLightSample(
        surfaceOffsetFromEyeMeters, uniforms.flashlightOriginOffsetAndRangeMeters, uniforms.flashlightDirectionAndPower,
        uniforms.flashlightConeAndReferenceDistance);
    float screenSpaceOcclusion = sampleScreenSpaceAmbientOcclusion(
        screenSpaceAmbientOcclusionTexture, cascadeShadowUniforms, input.clipPosition.xy);
    if (sparseSdfConeActive) {
        const float sdfConeOcclusion = evaluateSparseSdfConeAmbientOcclusion(
            sparseSdfGrid, sparseSdfBrickAtlas, sparseSdfIndirectionClipmap, materialCoordinatesMeters,
            surfaceNormalChartUnit, eyeDistanceMeters);
        screenSpaceOcclusion = min(screenSpaceOcclusion, sdfConeOcclusion);
    }

    float3 reflectedRadiance = float3(0.0, 0.0, 0.0);
    float3 directEmissionRadiance = float3(0.0, 0.0, 0.0);
    float resolvedEmissionTemperatureKelvin = 0.0;
    bool useDirectEmissionRadiance = false;
    if (isThreeDimensionalSurfel) {
        reflectedRadiance = evaluateDeferredThreeDimensionalSurfelRadiance(
            sample, surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPi,
            moonDirectionUnit, directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance, flashlightSample,
            screenSpaceOcclusion, resolvedEmissionTemperatureKelvin);
    } else if (isDynamicVoxel) {
        reflectedRadiance = evaluateDeferredDynamicVoxelRadiance(
            sample, surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPi,
            moonDirectionUnit, directMoonIrradianceOverPi, lunarIrradianceScale, diffuseSkyAndBounceIrradiance,
            flashlightSample, screenSpaceOcclusion, directEmissionRadiance);
        useDirectEmissionRadiance = true;
#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    } else if (channelIdentifier == visibilityChannelOpaqueFluid) {
        reflectedRadiance = evaluateDeferredOpaqueFluidRadiance(
            sample, magmaCrustUniforms, uniforms, materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit,
            viewDirectionUnit, sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit,
            directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance, flashlightSample, eyeDistanceMeters,
            screenSpaceOcclusion, resolvedEmissionTemperatureKelvin);
#endif
    } else {
        const bool isBandBGpuMeshlet = channelIdentifier == visibilityChannelCdlodTerrain;
        reflectedRadiance = evaluateDeferredTerrainMatterRadiance(
            sample, uniforms,
#ifndef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
            magmaCrustUniforms,
#endif
            materialCoordinatesMeters, surfaceNormalUnit, radialUpUnit, viewDirectionUnit, sunDirectionUnit,
            directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance,
            flashlightSample, eyeDistanceMeters, screenSpaceOcclusion, isBandBGpuMeshlet,
            resolvedEmissionTemperatureKelvin);
    }

    DeferredSurfaceShadingOutput output;
    output.depth = deviceDepth;
#ifdef DERIVEAN_DEFERRED_FAST_FROXEL_ONLY
    const float3 emissionRadiance = useDirectEmissionRadiance
        ? directEmissionRadiance
        : resolveSurfaceEmissionRadiance(resolvedEmissionTemperatureKelvin, uniforms.ambientMoltenSkinParameters);
    float3 surfaceRadiance = reflectedRadiance + emissionRadiance;
    if (atmospherePressureScale > 0.0 && eyeDistanceMeters > 1.0e-3) {
        float3 airTransmittance = float3(1.0, 1.0, 1.0);
        float3 airInscatter = float3(0.0, 0.0, 0.0);
        sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
            aerialPerspectiveInscatterTexture, aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms,
            input.clipPosition.xy, eyeDistanceMeters, airTransmittance, airInscatter);
        composeLocalValleyHeightHaze(
            surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
            uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x, planetRadiusMeters,
            atmospherePressureScale, uniforms.atmosphericOptics, uniforms.surfaceWeatheringAndValleyHazeParameters,
            airTransmittance, airInscatter, eyeDistanceMeters, surfaceRadiusMeters, radialUpUnit,
            uniforms.flashlightConeAndReferenceDistance.w, atmosphereLookupUniforms.normalizedAfterglowAndReserved.w);
        surfaceRadiance = surfaceRadiance * airTransmittance + airInscatter;
    }
    output.color =
        resolveSurfaceDisplayOutput(surfaceRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5);
    return output;
#else
    if (useDirectEmissionRadiance) {
        const float3 resolvedRadiance = applySurfaceAtmosphericAndCloudAerialPerspectiveWithLookup(
            volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
            aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, reflectedRadiance + directEmissionRadiance,
            surfacePointMeters, surfaceOffsetFromEyeMeters, uniforms.localObserverAndSolarRadiusRadians.xyz,
            uniforms.localSunAndCellsPerSide.xyz, uniforms.solarIrradianceAndLightingOptions.x,
            uniforms.localMoonDirectionAndIrradianceScale.xyz, uniforms.localMoonDirectionAndIrradianceScale.w,
            planetRadiusMeters, uniforms.solarIrradianceAndLightingOptions.w, atmospherePressureScale,
            uniforms.localObserverAndSolarRadiusRadians.w, uniforms.atmosphericOptics, uniforms.localEclipseGeometry,
            uniforms.regionalGeometry.y != 0u, uniforms.chartEastWorldAndReserved.xyz,
            uniforms.chartUpWorldAndReserved.xyz, uniforms.chartSouthWorldAndReserved.xyz, input.clipPosition.xy,
            uniforms.cascadeAnchorSurfacePointAndReserved.w, uniforms.surfaceWeatheringAndValleyHazeParameters,
            uniforms.flashlightConeAndReferenceDistance.w);
        output.color =
            resolveSurfaceDisplayOutput(resolvedRadiance, 1.0, uniforms.cameraExposureScale, uniforms.linearHdrOutput > 0.5);
        return output;
    }
    output.color = finalizeSurfaceFragmentDisplayOutput(
        volumetricCloudShapeTexture, volumetricCloudDetailTexture, aerialPerspectiveInscatterTexture,
        aerialPerspectiveOpticalDepthTexture, atmosphereLookupUniforms, uniforms, reflectedRadiance,
        resolvedEmissionTemperatureKelvin, surfacePointMeters, surfaceOffsetFromEyeMeters, input.clipPosition.xy,
        planetRadiusMeters, atmospherePressureScale);
    return output;
#endif
}
