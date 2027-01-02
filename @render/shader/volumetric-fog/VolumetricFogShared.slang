// Shared Frostbite / Wronski exponential-depth 3D froxel volumetric fog constants, std140 uniform layouts,
// Jendersie & d'Eon (SIGGRAPH 2023) Henyey-Greenstein + Draine Mie phase function, 64^3 Spatiotemporal Blue Noise
// lookup, single-tap Pass 3 integrated lookup, and water-reflection fog lookup.
// References: Wronski (SIGGRAPH 2014); Hillaire (SIGGRAPH 2015, Frostbite); Jendersie & d'Eon (SIGGRAPH 2023);
// Wolfe et al. (EGSR 2022) (docs/credits.md).
#pragma once

#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/MieScatteringPhase.slang"

static const uint volumetricFogFeatureFlagSparseSignedDistanceActive = 1u << 0u;
static const uint volumetricFogFeatureFlagColumnContextClipmapActive = 1u << 1u;
static const uint volumetricFogFeatureFlagVirtualShadowMapActive = 1u << 2u;
static const uint volumetricFogFeatureFlagSurfaceClipmapActive = 1u << 3u;
static const uint volumetricFogFeatureFlagTransmittanceLookupActive = 1u << 4u;
static const uint volumetricFogFeatureFlagRadianceCascadesActive = 1u << 5u;
static const uint volumetricFogFeatureFlagAuroraAmbientActive = 1u << 6u;
static const uint volumetricFogFeatureFlagTemporalHistoryValid = 1u << 7u;
static const uint volumetricFogFeatureFlagCloudShadowActive = 1u << 8u;
static const uint volumetricFogFeatureFlagSolarEclipseActive = 1u << 9u;
static const uint volumetricFogFeatureFlagHierarchicalDepthActive = 1u << 10u;
static const uint volumetricFogFeatureFlagSpatiotemporalJitterEnabled = 1u << 11u;

static const float volumetricFogLocalLightKindPoint = 0.0;
static const float volumetricFogLocalLightKindLineSegment = 1.0;
static const float volumetricFogLocalLightKindSpotCone = 2.0;

static const float volumetricFogFourPi = 12.566370614359172;
static const float volumetricFogInverseFourPi = 0.07957747154594767;
static const float volumetricFogSafeMaximumHalfRadiance = 60000.0;

// Matches C++ VolumetricFogLocalLight (80 bytes, std140).
struct VolumetricFogLocalLight {
    float4 positionStartAndRangeMeters;
    float4 positionEndAndCoreRadiusMeters;
    float4 radianceColorAndLightKind;
    float4 spotDirectionAndInnerCosine;
    float4 spotOuterCosineAndScatteringParameters;
};

// Matches C++ VolumetricFogInjectUniforms (144 bytes, std140).
struct VolumetricFogInjectUniforms {
    float4x4 previousUnjitteredViewProjection;
    float4 cameraDisplacementAndTemporalAlpha;
    float4 depthDistributionParameters;
    float4 densityAndHandoffParameters;
    uint4 gridDimensionsAndFrameIndex;
    uint4 featureFlagsAndLightCount;
};

// Matches C++ VolumetricFogIntegrateUniforms (32 bytes, std140).
struct VolumetricFogIntegrateUniforms {
    float4 depthDistributionParameters;
    uint4 gridDimensionsAndActiveFlag;
};

// Matches C++ VolumetricFogApplyUniforms (64 bytes, std140).
struct VolumetricFogApplyUniforms {
    float4 depthDistributionParameters;
    float4 exposureAndOutputFlags;
    float4 viewportOriginAndInverseSize;
    float4 targetInverseDimensionsAndPlanes;
};

#ifdef DERIVEAN_DXIL
typedef ByteAddressBuffer AuroraAmbientIrradianceReadBuffer;
typedef ByteAddressBuffer VolumetricFogLocalLightReadBuffer;
#else
typedef StructuredBuffer<float4> AuroraAmbientIrradianceReadBuffer;
typedef StructuredBuffer<VolumetricFogLocalLight> VolumetricFogLocalLightReadBuffer;
#endif

float4 loadAuroraAmbientLobeFromBuffer(AuroraAmbientIrradianceReadBuffer auroraBuffer, uint lobeIndex) {
#ifdef DERIVEAN_DXIL
    return asfloat(auroraBuffer.Load4(lobeIndex * 16u));
#else
    return auroraBuffer[lobeIndex];
#endif
}

VolumetricFogLocalLight loadVolumetricFogLocalLightFromBuffer(VolumetricFogLocalLightReadBuffer lightBuffer,
                                                              uint lightIndex) {
#ifdef DERIVEAN_DXIL
    return lightBuffer.Load<VolumetricFogLocalLight>(lightIndex * 80u);
#else
    return lightBuffer[lightIndex];
#endif
}

// Reconstructs the linear eye-relative view ray for normalized viewport coordinates in [0, 1]^2 (unit Z along look).
float3 reconstructVolumetricFogEyeRelativeRay(VisibilityCameraFrameUniforms cameraFrame,
                                              float2 viewportNormalizedCoordinate) {
    const float2 normalizedDevice =
        float2(viewportNormalizedCoordinate.x * 2.0 - 1.0, 1.0 - viewportNormalizedCoordinate.y * 2.0);
    return cameraFrame.viewLookAndNearPlaneMeters.xyz +
           cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevice.x +
           cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevice.y;
}

// Exponential depth slice mapping: z(w) = near * exp2(log2(far / near) * w) (Wronski 2014; Hillaire 2015).
float volumetricFogSliceNormalizedToViewDepthMeters(float4 depthDistributionParameters, float sliceNormalized) {
    return depthDistributionParameters.x * exp2(depthDistributionParameters.z * sliceNormalized);
}

float volumetricFogViewDepthMetersToSliceNormalized(float4 depthDistributionParameters, float linearViewDepthMeters) {
    const float safeDepthMeters = max(linearViewDepthMeters, depthDistributionParameters.x);
    return saturate(log2(safeDepthMeters / max(depthDistributionParameters.x, 1.0e-4)) * depthDistributionParameters.w);
}

float volumetricFogSliceIndexToViewDepthMeters(float4 depthDistributionParameters, uint sliceIndex, uint depthSlices,
                                               float sliceSubFraction) {
    const float sliceNormalized = (float(sliceIndex) + sliceSubFraction) / max(float(depthSlices), 1.0);
    return volumetricFogSliceNormalizedToViewDepthMeters(depthDistributionParameters, sliceNormalized);
}

// Blends exact #811 Jendersie & d'Eon (SIGGRAPH 2023) HG+Draine Mie single-scattering phase with gentle isotropic
// multi-scattering floor in optically dense fog.
float evaluateVolumetricFogPhase(float cosineScatteringAngle, float dropletDiameterMicrometers,
                                 float localOpticalDensity) {
    const float singleScatterPhase = evaluateBoundedJendersieDeonMiePhase(
        cosineScatteringAngle, dropletDiameterMicrometers, 4.5, 0.84);
    const float multiScatterFraction = saturate(0.14 + 0.24 * saturate(localOpticalDensity * 12.0));
    return lerp(singleScatterPhase, volumetricFogInverseFourPi, multiScatterFraction);
}

// Samples the 64x64x64 R8_UNORM Spatiotemporal Blue Noise (STBN) lookup volume for 1-sample froxel depth jitter.
float sampleSpatiotemporalBlueNoise(Sampler3D spatiotemporalBlueNoiseTexture, uint3 froxelCoordinate,
                                    uint frameIndex) {
    const uint wrappedX = froxelCoordinate.x & 63u;
    const uint wrappedY = froxelCoordinate.y & 63u;
    const uint wrappedZ = (froxelCoordinate.z + frameIndex * 17u) & 63u;
    const float3 sampleCoordinate = (float3(float(wrappedX), float(wrappedY), float(wrappedZ)) + float3(0.5, 0.5, 0.5)) *
                                    (1.0 / 64.0);
    return spatiotemporalBlueNoiseTexture.SampleLevel(sampleCoordinate, 0.0).r;
}

// Single hardware 3D trilinear lookup into the front-to-back integrated volumetric fog frustum volume.
float4 sampleIntegratedVolumetricFogByDepthDistribution(Sampler3D<half4> integratedVolumetricFogTexture,
                                                        float4 depthDistributionParameters,
                                                        float2 viewportNormalizedCoordinate,
                                                        float linearViewDepthMeters) {
    if (depthDistributionParameters.w <= 1.0e-5) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }
    const float fogNearPlaneMeters = depthDistributionParameters.x;
    if (linearViewDepthMeters <= fogNearPlaneMeters) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }
    const float sliceNormalized =
        volumetricFogViewDepthMetersToSliceNormalized(depthDistributionParameters, linearViewDepthMeters);
    const float continuousSlice = sliceNormalized * 64.0;
    const float texelCoordinateW = clamp((continuousSlice - 0.5) * (1.0 / 64.0), 0.5 / 64.0, 63.5 / 64.0);
    const float4 sampledFog =
        float4(integratedVolumetricFogTexture.SampleLevel(
            float3(saturate(viewportNormalizedCoordinate), texelCoordinateW), 0.0));
    const float3 sanitizedInScatter = max(sampledFog.rgb, float3(0.0, 0.0, 0.0));
    const float sanitizedTransmittance = saturate(sampledFog.a);
    const float sliceZeroFade = saturate(continuousSlice);
    return float4(sanitizedInScatter * sliceZeroFade, lerp(1.0, sanitizedTransmittance, sliceZeroFade));
}

// Single hardware 3D trilinear lookup into the front-to-back integrated volumetric fog frustum volume (Pass 3).
// Returns (accumulatedInScatterRgb, viewTransmittance) with exact smooth ramp from camera near plane to slice 0 back.
float4 sampleIntegratedVolumetricFog(Sampler3D<half4> integratedVolumetricFogTexture,
                                     VolumetricFogApplyUniforms applyUniforms, float2 viewportNormalizedCoordinate,
                                     float linearViewDepthMeters) {
    if (applyUniforms.exposureAndOutputFlags.z <= 0.5) {
        return float4(0.0, 0.0, 0.0, 1.0);
    }
    return sampleIntegratedVolumetricFogByDepthDistribution(
        integratedVolumetricFogTexture, applyUniforms.depthDistributionParameters, viewportNormalizedCoordinate,
        linearViewDepthMeters);
}

// Evaluates volumetric fog wisps reflected on translucent river/lake/ocean surfaces without double-counting the
// foreground [0, waterDepth] slab (which Pass 3 applies after TranslucentFluidDraw).
float3 evaluateWaterReflectedVolumetricFog(Sampler3D<half4> integratedVolumetricFogTexture,
                                           float4 depthDistributionParameters, float4x4 viewProjectionMatrix,
                                           float3 waterEyeRelativeMeters, float3 reflectedDirectionUnit,
                                           float waterLinearViewDepthMeters, float fresnelReflectance) {
    if (depthDistributionParameters.w <= 1.0e-5 || fresnelReflectance <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    const float probeDistanceMeters = clamp(waterLinearViewDepthMeters * 0.75 + 22.0, 22.0, 240.0);
    const float3 reflectedProbePoint = waterEyeRelativeMeters + reflectedDirectionUnit * probeDistanceMeters;
    const float4 clipPosition = mul(viewProjectionMatrix, float4(reflectedProbePoint, 1.0));
    if (clipPosition.w <= depthDistributionParameters.x) {
        return float3(0.0, 0.0, 0.0);
    }
    const float2 normalizedDevice = clipPosition.xy * rcp(clipPosition.w);
    const float2 reflectedViewportCoordinate =
        float2(normalizedDevice.x * 0.5 + 0.5, 0.5 - normalizedDevice.y * 0.5);
    const float2 edgeClearance =
        min(reflectedViewportCoordinate, float2(1.0, 1.0) - reflectedViewportCoordinate);
    const float screenEdgeFade = smoothstep(0.0, 0.08, min(edgeClearance.x, edgeClearance.y));
    if (screenEdgeFade <= 1.0e-4) {
        return float3(0.0, 0.0, 0.0);
    }
    const float4 fogAtReflectedProbe = sampleIntegratedVolumetricFogByDepthDistribution(
        integratedVolumetricFogTexture, depthDistributionParameters, reflectedViewportCoordinate, clipPosition.w);
    const float4 fogForegroundBeforeWater = sampleIntegratedVolumetricFogByDepthDistribution(
        integratedVolumetricFogTexture, depthDistributionParameters, reflectedViewportCoordinate,
        min(waterLinearViewDepthMeters * 0.85, clipPosition.w));
    const float foregroundTransmittance = max(fogForegroundBeforeWater.a, 0.15);
    const float3 aboveWaterInScatterRgb =
        max((fogAtReflectedProbe.rgb - fogForegroundBeforeWater.rgb) / foregroundTransmittance,
            float3(0.0, 0.0, 0.0));
    return aboveWaterInScatterRgb * (fresnelReflectance * screenEdgeFade);
}
