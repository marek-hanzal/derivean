// Cohesive Pass 2 of Yusov (SIGGRAPH 2013) Epipolar Sampling God Rays (297 lines): indirect-dispatched sparse physical
// HG + Draine Mie (#811) + Rayleigh volumetric single-scattering raymarcher operating strictly on compacted
// discontinuity + coarse-anchor epipolar source samples. Samples authoritative #727 Virtual Shadow Maps (1-tap per
// march step), SurfaceLightingClipmap heightfield horizon shadows, 2-channel Beer Volumetric Shadow Maps (#805) with
// analytic CloudShadows fallback, solar eclipse disc visibility, and AtmosphereLookupTextures direct solar
// transmittance with energy-conserving Beer-Lambert view extinction.
// References: Yusov (SIGGRAPH 2013); Jendersie & d'Eon (2023); Draine (2003); Bruneton & Neyret (2008);
// Hillaire (2020); Lokovic & Veach (2000); Epic Games / Wright, Karis & Wihlidal (2021-2022) (docs/credits.md).
#include "eclipse-light/SolarDiscVisibility.slang"
#include "epipolar-god-rays/EpipolarGodRaysShared.slang"
#include "epipolar-god-rays/EpipolarVolumetricShadows.slang"
#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "volumetric-shadows/SampleVolumetricBeerShadowMap.slang"
#include "world/CloudShadows.slang"
#include "world/MieScatteringPhase.slang"

#ifdef DERIVEAN_DXIL
Sampler2D epipolarDepthTexture : register(t0, space0) : register(s0, space0);
Sampler2D virtualShadowPhysicalAtlasTexture : register(t1, space0) : register(s1, space0);
Sampler2DArray surfaceLightingClipmapHeightTexture : register(t2, space0) : register(s2, space0);
Sampler2D<half4> atmosphereDirectTransmittanceTexture : register(t3, space0) : register(s3, space0);
ByteAddressBuffer epipolarSliceEndpointsBuffer : register(t4, space0);
ByteAddressBuffer epipolarRaymarchWorkListBuffer : register(t5, space0);
ByteAddressBuffer epipolarIndirectDispatchAndCountersBuffer : register(t6, space0);
VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer : register(t7, space0);
VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer : register(t8, space0);
WTexture2D<float4> epipolarInitialScatteringTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<VirtualShadowMapUniforms> virtualShadowMapUniforms : register(b2, space2);
ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms : register(b3, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<VirtualShadowMapUniforms> virtualShadowMapUniforms;
[[vk::binding(3, 2)]] ConstantBuffer<EpipolarGodRaysUniforms> epipolarUniforms;
[[vk::binding(0, 0)]] Sampler2D epipolarDepthTexture;
[[vk::binding(1, 0)]] Sampler2D virtualShadowPhysicalAtlasTexture;
[[vk::binding(2, 0)]] Sampler2DArray surfaceLightingClipmapHeightTexture;
[[vk::binding(3, 0)]] Sampler2D<half4> atmosphereDirectTransmittanceTexture;
[[vk::binding(4, 0)]] StructuredBuffer<float4> epipolarSliceEndpointsBuffer;
[[vk::binding(5, 0)]] StructuredBuffer<uint> epipolarRaymarchWorkListBuffer;
[[vk::binding(6, 0)]] StructuredBuffer<uint> epipolarIndirectDispatchAndCountersBuffer;
[[vk::binding(7, 0)]] VirtualShadowPageTableReadBuffer virtualShadowPageTableBuffer;
[[vk::binding(8, 0)]] VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> epipolarInitialScatteringTexture;
#endif

uint loadRaymarchCounterWord(uint wordIndex) {
#ifdef DERIVEAN_DXIL
    return epipolarIndirectDispatchAndCountersBuffer.Load(wordIndex * 4u);
#else
    return epipolarIndirectDispatchAndCountersBuffer[wordIndex];
#endif
}

uint loadRaymarchWorkItem(uint workIndex) {
#ifdef DERIVEAN_DXIL
    return epipolarRaymarchWorkListBuffer.Load(workIndex * 4u);
#else
    return epipolarRaymarchWorkListBuffer[workIndex];
#endif
}

float4 loadEpipolarSliceEndpoints(uint sliceIndex) {
#ifdef DERIVEAN_DXIL
    return epipolarSliceEndpointsBuffer.Load<float4>(sliceIndex * 16u);
#else
    return epipolarSliceEndpointsBuffer[sliceIndex];
#endif
}

[numthreads(epipolarRaymarchThreadGroupSize, 1, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint totalWorkCount = loadRaymarchCounterWord(epipolarCounterRaymarchedWord);
    if (threadIdentifier.x >= totalWorkCount) {
        return;
    }

    const uint packedWorkItem = loadRaymarchWorkItem(threadIdentifier.x);
    const uint sliceIndex = packedWorkItem >> 16u;
    const uint sampleIndex = packedWorkItem & 0xFFFFu;
    if (sliceIndex >= epipolarSliceCount || sampleIndex >= epipolarSampleCount) {
        return;
    }

    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float solarLuminosityScale = max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0);
    if (atmospherePressureScale <= 1.0e-5 || solarLuminosityScale <= 1.0e-5) {
        epipolarInitialScatteringTexture.Store(uint2(sampleIndex, sliceIndex), float4(0.0, 0.0, 0.0, 1.0));
        return;
    }

    const float4 sliceEndpoints = loadEpipolarSliceEndpoints(sliceIndex);
    const float sampleFraction = float(sampleIndex) * (1.0 / float(epipolarMaximumSampleIndex));
    const float2 sampleNormalizedDevice = lerp(sliceEndpoints.xy, sliceEndpoints.zw, sampleFraction);
    const float3 eyeRelativeRay = reconstructEpipolarEyeRelativeRay(cameraFrame, sampleNormalizedDevice);
    const float rayLength = max(length(eyeRelativeRay), 1.0e-5);
    const float3 viewDirectionUnit = eyeRelativeRay / rayLength;
    const float2 epipolarTextureCoordinate = float2((float(sampleIndex) + 0.5) * (1.0 / float(epipolarSampleCount)),
                                                    (float(sliceIndex) + 0.5) * (1.0 / float(epipolarSliceCount)));
    const float linearViewDepthMeters = epipolarDepthTexture.SampleLevel(epipolarTextureCoordinate, 0.0).r;
    const float maximumMarchMeters = max(epipolarUniforms.sunScreenNormalizedAndParameters.z, 100.0);
    const float minimumMarchMeters = 2.0;
    const float endMarchMeters = (linearViewDepthMeters >= epipolarSkyDepthThresholdMeters)
                                     ? maximumMarchMeters
                                     : min(linearViewDepthMeters * rayLength, maximumMarchMeters);
    const float3 rawSunDirection = surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float sunDirectionLength = length(rawSunDirection);
    if (endMarchMeters <= minimumMarchMeters + 1.0 || sunDirectionLength <= 1.0e-5) {
        epipolarInitialScatteringTexture.Store(uint2(sampleIndex, sliceIndex), float4(0.0, 0.0, 0.0, 1.0));
        return;
    }
    const float3 sunDirectionUnit = rawSunDirection / sunDirectionLength;
    const UnpackedAtmosphericOptics unpackedOptics = unpackAtmosphericOptics(surfaceUniforms.atmosphericOptics);
    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float densityScaleHeightMeters = max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 100.0);
    const float inverseRayleighScaleHeight = 1.0 / densityScaleHeightMeters;
    const float inverseMieScaleHeight = inverseRayleighScaleHeight / max(unpackedOptics.mieScaleHeightRatio, 0.12);
    const uint featureFlags = epipolarUniforms.featureFlagsAndReserved.x;
    const bool virtualShadowActive = (featureFlags & epipolarFlagVirtualShadowActive) != 0u;
    const bool clipmapActive = (featureFlags & epipolarFlagClipmapActive) != 0u;
    const bool transmittanceLookupActive = (featureFlags & epipolarFlagTransmittanceLookupActive) != 0u;
    const bool cloudShadowActive = (featureFlags & epipolarFlagCloudShadowActive) != 0u;
    const bool solarEclipseActive = (featureFlags & epipolarFlagSolarEclipseActive) != 0u;
    const bool antisolarMode = (featureFlags & epipolarFlagAntisolarMode) != 0u;
    const float cosineScatteringAngle = clamp(dot(viewDirectionUnit, sunDirectionUnit), -1.0, 1.0);
    float shaftRayleighPhase = 0.0;
    float shaftMiePhase = 0.0;
    if (antisolarMode) {
        evaluateEpipolarScatteringPhases(cosineScatteringAngle, unpackedOptics.mieAsymmetry, true, shaftRayleighPhase,
                                         shaftMiePhase);
    } else {
        const float effectiveMieAsymmetry = clamp(max(unpackedOptics.mieAsymmetry, 0.68), 0.68, 0.82);
        const float shaftDropletDiameterMicrometers = lerp(6.5, 11.5, saturate((effectiveMieAsymmetry - 0.68) / 0.14));
        const float forwardMiePhase =
            evaluateBoundedJendersieDeonMiePhase(cosineScatteringAngle, shaftDropletDiameterMicrometers, 3.2);
        shaftMiePhase = 0.72 * forwardMiePhase + 0.28 * evaluateDraineScatteringPhase(cosineScatteringAngle, 0.35, 0.4);
        shaftRayleighPhase = evaluateRayleighPhase(cosineScatteringAngle);
    }
    const float3 seaLevelRayleighCoefficient = unpackedOptics.physicalRayleigh * inverseRayleighScaleHeight;
    const float3 seaLevelMieCoefficient =
        max(unpackedOptics.physicalMie, float3(0.008, 0.008, 0.008) * smoothstep(0.0, 0.35, atmospherePressureScale)) *
        inverseMieScaleHeight;
    const float3 seaLevelExtinctionBase =
        seaLevelRayleighCoefficient + (unpackedOptics.physicalMieAndAbsorption * inverseMieScaleHeight);
    const float valleyHazeScaleHeightMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.w;
    const float valleyFloorElevationMeters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.z;
    const float climaticLoading = max(saturate(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.x),
                                      saturate(surfaceUniforms.surfaceWeatheringAndValleyHazeParameters.y));
    const float valleyAerosolBasePerMeter =
        (valleyHazeScaleHeightMeters > 1.0)
            ? (lerp(1.20e-4, 2.20e-4, climaticLoading) * smoothstep(0.0, 0.35, atmospherePressureScale))
            : 0.0;

    const uint maximumSteps = clamp(epipolarUniforms.featureFlagsAndReserved.z, 8u, 24u);
    const uint stepCount = clamp(uint(ceil((endMarchMeters - minimumMarchMeters) * (1.0 / 45.0))), 8u, maximumSteps);
    const float inverseStepCount = 1.0 / float(stepCount);
    const float stepJitter = evaluateVirtualShadowGradientNoise(float2(float(sampleIndex), float(sliceIndex)));
    const float marchSpanMeters = endMarchMeters - minimumMarchMeters;
    const float solarIrradianceScale = solarLuminosityScale * referenceSolarIrradianceScale;
    float3 accumulatedRadianceRgb = float3(0.0, 0.0, 0.0);
    float3 viewTransmittanceRgb = float3(1.0, 1.0, 1.0);
    float previousDistanceMeters = minimumMarchMeters;

    [loop]
    for (uint stepIndex = 0u; stepIndex < stepCount; ++stepIndex) {
        const float nextFraction = float(stepIndex + 1u) * inverseStepCount;
        const float nextDistanceMeters =
            minimumMarchMeters + marchSpanMeters * (0.18 * nextFraction + 0.82 * nextFraction * nextFraction);
        const float stepLengthMeters = max(nextDistanceMeters - previousDistanceMeters, 0.0);
        const float midpointDistanceMeters = previousDistanceMeters + stepLengthMeters * (0.25 + 0.50 * stepJitter);
        previousDistanceMeters = nextDistanceMeters;
        if (stepLengthMeters <= 1.0e-3) {
            continue;
        }

        const float3 stepOffsetFromEyeMeters = viewDirectionUnit * midpointDistanceMeters;
        const float3 planetCenteredPointMeters =
            stepOffsetFromEyeMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
        const float stepRadiusMeters = max(length(planetCenteredPointMeters), 1.0);
        const float stepAltitudeMeters = max(0.0, stepRadiusMeters - planetRadiusMeters);
        const float3 radialUpUnit = planetCenteredPointMeters / stepRadiusMeters;
        const float solarZenithCosine = clamp(dot(radialUpUnit, sunDirectionUnit), -1.0, 1.0);

        const float rayleighDensity = exp(-stepAltitudeMeters * inverseRayleighScaleHeight);
        const float mieDensity = exp(-stepAltitudeMeters * inverseMieScaleHeight);
        const float fogDensity =
            (unpackedOptics.groundFogExtinctionPerMeter > 1.0e-9)
                ? exp(-stepAltitudeMeters / unpackedOptics.groundFogScaleHeightMeters)
                : 0.0;
        const float valleyDensity =
            (valleyAerosolBasePerMeter > 1.0e-9)
                ? exp(-min(max(stepAltitudeMeters - valleyFloorElevationMeters, 0.0) / valleyHazeScaleHeightMeters, 32.0))
                : 0.0;
        const float nearFieldFroxelHandoff =
            ((surfaceUniforms.regionalGeometry.x & 16u) != 0u)
                ? smoothstep(380.0, 620.0, midpointDistanceMeters)
                : 1.0;
        const float localAerosolExtinction =
            (unpackedOptics.groundFogExtinctionPerMeter * fogDensity + valleyAerosolBasePerMeter * valleyDensity) *
            nearFieldFroxelHandoff;
        const float3 stepExtinctionRgb =
            seaLevelExtinctionBase * max(rayleighDensity, mieDensity) +
            float3(localAerosolExtinction, localAerosolExtinction, localAerosolExtinction);
        const float3 stepTransmittanceRgb = exp(-stepExtinctionRgb * stepLengthMeters);

        float directSolarVisibility = evaluateVolumetricSphericalSolarVisibility(
            stepRadiusMeters, planetRadiusMeters, solarZenithCosine,
            surfaceUniforms.localObserverAndSolarRadiusRadians.w);
        if (directSolarVisibility > 1.0e-3) {
            if (solarEclipseActive) {
                directSolarVisibility *= evaluatePlanetSolarVisibility(
                    planetCenteredPointMeters / planetRadiusMeters, radialUpUnit,
                    surfaceUniforms.localEclipseGeometry);
            }
            if (directSolarVisibility > 1.0e-3 && virtualShadowActive) {
                bool sampledValidVirtualShadow = false;
                const float3 anchorPointMeters = stepOffsetFromEyeMeters + surfaceUniforms.eyeMetersAndRadius.xyz;
                const float virtualShadowVisibility = sampleVolumetricVirtualShadowVisibility(
                    virtualShadowPhysicalAtlasTexture, virtualShadowMapUniforms, virtualShadowPageTableBuffer,
                    anchorPointMeters, midpointDistanceMeters, sampledValidVirtualShadow);
                if (sampledValidVirtualShadow) {
                    directSolarVisibility *= virtualShadowVisibility;
                }
            }
            if (directSolarVisibility > 1.0e-3 && clipmapActive) {
                const float3 chartCoordinates =
                    reconstructChartCoordinatesFromEyeRelative(stepOffsetFromEyeMeters, surfaceUniforms.eyeMetersAndRadius);
                directSolarVisibility *= evaluateVolumetricClipmapHorizonShadow(
                    surfaceLightingClipmapHeightTexture, surfaceUniforms.surfaceClipmap, chartCoordinates.xz,
                    chartCoordinates.y, radialUpUnit, sunDirectionUnit, planetRadiusMeters,
                    surfaceUniforms.localObserverAndSolarRadiusRadians.w, surfaceUniforms.maximumPlanetaryReliefMeters);
            }
            if (directSolarVisibility > 1.0e-3) {
                if (antisolarMode) {
                    if (cloudShadowActive) {
                        directSolarVisibility *= evaluateEpipolarCloudShadowVisibility(
                            true, solarZenithCosine, radialUpUnit, sunDirectionUnit,
                            surfaceUniforms.chartEastWorldAndReserved.xyz, surfaceUniforms.chartUpWorldAndReserved.xyz,
                            surfaceUniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, stepAltitudeMeters,
                            surfaceUniforms.atmosphericOptics);
                    }
                } else {
                    const VolumetricBeerShadowEvaluation beerShadow =
                        evaluateVolumetricBeerShadowAtChartOffset(volumetricBeerShadowBuffer, stepOffsetFromEyeMeters);
                    if (beerShadow.mapCoverageWeight > 0.0) {
                        const float analyticCloudShadow = (cloudShadowActive && beerShadow.mapCoverageWeight < 0.999)
                            ? evaluateEpipolarCloudShadowVisibility(
                                  false, solarZenithCosine, radialUpUnit, sunDirectionUnit,
                                  surfaceUniforms.chartEastWorldAndReserved.xyz,
                                  surfaceUniforms.chartUpWorldAndReserved.xyz,
                                  surfaceUniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters,
                                  stepAltitudeMeters, surfaceUniforms.atmosphericOptics)
                            : 1.0;
                        directSolarVisibility *=
                            lerp(analyticCloudShadow, beerShadow.transmittance, beerShadow.mapCoverageWeight);
                    } else if (cloudShadowActive) {
                        directSolarVisibility *= evaluateEpipolarCloudShadowVisibility(
                            false, solarZenithCosine, radialUpUnit, sunDirectionUnit,
                            surfaceUniforms.chartEastWorldAndReserved.xyz, surfaceUniforms.chartUpWorldAndReserved.xyz,
                            surfaceUniforms.chartSouthWorldAndReserved.xyz, planetRadiusMeters, stepAltitudeMeters,
                            surfaceUniforms.atmosphericOptics);
                    }
                }
            }
        }

        if (directSolarVisibility > 1.0e-4) {
            float3 directSunTransmittanceRgb = float3(1.0, 1.0, 1.0);
            if (transmittanceLookupActive) {
                directSunTransmittanceRgb = sampleAtmosphereDirectTransmittanceLookup(
                    atmosphereDirectTransmittanceTexture, stepAltitudeMeters, solarZenithCosine, planetRadiusMeters,
                    densityScaleHeightMeters);
            } else {
                const float airMass = rcp(max(solarZenithCosine, 0.08));
                directSunTransmittanceRgb = exp(-unpackedOptics.physicalRayleigh * min(airMass, 18.0));
            }
            const float3 scatterCoefficientRgb =
                seaLevelRayleighCoefficient * (rayleighDensity * shaftRayleighPhase) +
                (seaLevelMieCoefficient * mieDensity +
                 float3(localAerosolExtinction, localAerosolExtinction, localAerosolExtinction)) *
                    shaftMiePhase;
            const float3 stepRadianceSourceRgb =
                scatterCoefficientRgb * directSunTransmittanceRgb * (solarIrradianceScale * directSolarVisibility);
            accumulatedRadianceRgb += viewTransmittanceRgb * stepRadianceSourceRgb *
                ((float3(1.0, 1.0, 1.0) - stepTransmittanceRgb) / max(stepExtinctionRgb, float3(1.0e-6, 1.0e-6, 1.0e-6)));
        }
        viewTransmittanceRgb *= stepTransmittanceRgb;
    }

    const half3 safeOutputRadiance =
        clampLinearRadianceToSafeHalf3(accumulatedRadianceRgb * epipolarUniforms.sunScreenNormalizedAndParameters.w);
    epipolarInitialScatteringTexture.Store(uint2(sampleIndex, sliceIndex), float4(float3(safeOutputRadiance), 1.0));
}
