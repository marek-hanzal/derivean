// Compute atmospheric shell + multi-layer 3D volumetric cloud raymarcher supporting both full-layer bootstrap
// (frame 0 / camera cut / optics change) and 4x4 Bayer quarter-resolution (1/16 pixel/frame) steady-state evaluation.
// Outputs linear HDR inscatter (.rgb) + normalized cloud parallax distance (.a) and spectral optical depth (.rgb) +
// cloud presence mask (.a) for zero-ghosting temporal reprojection.
// References: Bayer (1973); Schneider (2017, 2023 Nubis); Jendersie & d'Eon (2023); Warren (2019) (docs/credits.md).
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "volumetric-clouds/VolumetricCloudMultiLayerRaymarch.slang"
#include "volumetric-clouds/VolumetricCloudTemporalShared.slang"
#include "world/HighCirrusCloudSheet.slang"
#include "world/PlanetaryRayGeometry.slang"
#include "world/SkyAtmosphericShell.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half4> volumetricCloudShapeTexture : register(t0, space0) : register(s0, space0);
Sampler3D<half4> volumetricCloudDetailTexture : register(t1, space0) : register(s1, space0);
Sampler2D<half4> terrainBounceRadianceTexture : register(t2, space0) : register(s2, space0);
Sampler3D<half2> volumetricCloudAdvectionDensityTexture : register(t3, space0) : register(s3, space0);
VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer : register(t4, space0);
WTexture2D<float4> inscatterOutputTexture : register(u0, space1);
WTexture2D<float4> opticalDepthOutputTexture : register(u1, space1);
ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms : register(b0, space2);
ConstantBuffer<VolumetricCloudTemporalUniforms> temporalUniforms : register(b1, space2);
ConstantBuffer<TerrainBounceSamplingUniforms> bounceUniforms : register(b2, space2);
ConstantBuffer<VolumetricCloudAdvectionSamplingUniforms> advectionUniforms : register(b3, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<PlanetSurfaceSkyUniforms> uniforms;
[[vk::binding(1, 2)]] ConstantBuffer<VolumetricCloudTemporalUniforms> temporalUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<TerrainBounceSamplingUniforms> bounceUniforms;
[[vk::binding(3, 2)]] ConstantBuffer<VolumetricCloudAdvectionSamplingUniforms> advectionUniforms;
[[vk::binding(0, 0)]] Sampler3D<half4> volumetricCloudShapeTexture;
[[vk::binding(1, 0)]] Sampler3D<half4> volumetricCloudDetailTexture;
[[vk::binding(2, 0)]] Sampler2D<half4> terrainBounceRadianceTexture;
[[vk::binding(3, 0)]] Sampler3D<half2> volumetricCloudAdvectionDensityTexture;
[[vk::binding(4, 0)]] VolumetricBeerShadowReadBuffer volumetricBeerShadowBuffer;
[[vk::binding(0, 1)]] WTexture2D<float4> inscatterOutputTexture;
[[vk::binding(1, 1)]] WTexture2D<float4> opticalDepthOutputTexture;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint fullWidthPixels = temporalUniforms.layerAndQuarterDimensions.x;
    const uint fullHeightPixels = temporalUniforms.layerAndQuarterDimensions.y;
    const bool fullResolutionBootstrap = temporalUniforms.bayerOffsetBootstrapAndFrameIndex.z != 0u;
    const uint dispatchWidthPixels =
        fullResolutionBootstrap ? fullWidthPixels : temporalUniforms.layerAndQuarterDimensions.z;
    const uint dispatchHeightPixels =
        fullResolutionBootstrap ? fullHeightPixels : temporalUniforms.layerAndQuarterDimensions.w;
    if (threadIdentifier.x >= dispatchWidthPixels || threadIdentifier.y >= dispatchHeightPixels) {
        return;
    }

    const uint targetPixelX = fullResolutionBootstrap
        ? threadIdentifier.x
        : min(threadIdentifier.x * 4u + temporalUniforms.bayerOffsetBootstrapAndFrameIndex.x, fullWidthPixels - 1u);
    const uint targetPixelY = fullResolutionBootstrap
        ? threadIdentifier.y
        : min(threadIdentifier.y * 4u + temporalUniforms.bayerOffsetBootstrapAndFrameIndex.y, fullHeightPixels - 1u);

    const float horizonScissorHeightPixels = temporalUniforms.scissorHistoryAndBlendParameters.x;
    if (horizonScissorHeightPixels > 0.5 && float(targetPixelY) >= horizonScissorHeightPixels) {
        inscatterOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, 0.0));
        opticalDepthOutputTexture.Store(threadIdentifier.xy, float4(32.0, 32.0, 32.0, 0.0));
        return;
    }

    const float3 observerPositionMeters = uniforms.observerPositionMeters.xyz;
    const float planetRadiusMeters = uniforms.atmosphericShellParameters.z;
    const float3 worldRay = reconstructSkyWorldRayFromPixelCenter(
        float2(float(targetPixelX), float(targetPixelY)), float2(float(fullWidthPixels), float(fullHeightPixels)),
        uniforms.worldLookAndExposure.xyz, uniforms.worldRight.xyz, uniforms.worldUp.xyz
    );
    const float3 viewDirectionUnit = normalize(worldRay);
    const PlanetaryRayFrame rayFrame = buildPlanetaryRayFrame(observerPositionMeters, viewDirectionUnit);
    const float requestedOccluderRadiusMeters =
        uniforms.observerPositionMeters.w > 0.0 ? uniforms.observerPositionMeters.w : planetRadiusMeters;
    const float effectiveOccluderRadiusMeters =
        evaluateEffectiveSolidOccluderRadius(requestedOccluderRadiusMeters, rayFrame.observerRadiusMeters);
    const bool occludedBySolidPlanet = (rayFrame.observerProjectionMeters < 0.0) &&
        (rayFrame.impactDistanceSquared < effectiveOccluderRadiusMeters * effectiveOccluderRadiusMeters);
    const float limbCosine = clamp(effectiveOccluderRadiusMeters / max(rayFrame.observerRadiusMeters, 1.0), 0.0, 1.0);
    const float limbSine = sqrt(max(0.0, 1.0 - limbCosine * limbCosine));
    const float rayUpwardSine = rayFrame.observerProjectionMeters / max(rayFrame.observerRadiusMeters, 1.0);
    const bool deeplyOccludedBySolidPlanet = occludedBySolidPlanet && (rayUpwardSine < -(limbSine + 0.045));

    const float atmospherePressureScale = uniforms.atmosphericShellParameters.x;
    float3 totalTransmittance = float3(1.0, 1.0, 1.0);
    float3 totalInscatter = float3(0.0, 0.0, 0.0);
    float normalizedParallaxDistance = occludedBySolidPlanet ? 0.0 : 1.0;
    float cloudPresenceMask = 0.0;

    if (atmospherePressureScale > 0.0 && !deeplyOccludedBySolidPlanet) {
        const float3 sunDirectionUnit = uniforms.layout.sunDirectionAndIrradianceScale.xyz;
        const float solarLuminosityScale = uniforms.layout.sunDirectionAndIrradianceScale.w;
        const float densityScaleHeightMeters = uniforms.atmosphericShellParameters.y;
        const float solarAngularRadiusRadians = asin(clamp(uniforms.layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
        const bool enableLunarEclipse = uniforms.layout.solarDiscAndEclipseModes.w > 0.5;
        const float lunarEclipseUmbraWeight = uniforms.worldUp.w * smoothstep(0.0, 0.25, atmospherePressureScale);
        const float2 ditherPixelPosition = float2(float(targetPixelX), float(targetPixelY));

        VolumetricCloudDualCrossingSample midLayerSample;
        const VolumetricCloudDualCrossingSample cloudSample = evaluateMultiLayerVolumetricClouds3D(
            volumetricCloudShapeTexture, volumetricCloudDetailTexture, terrainBounceRadianceTexture, bounceUniforms,
            volumetricCloudAdvectionDensityTexture, advectionUniforms, volumetricBeerShadowBuffer,
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
            uniforms.layout.moonDirectionAndAngularRadius.xyz, uniforms.worldRight.w,
            observerPositionMeters, planetRadiusMeters, densityScaleHeightMeters,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, ditherPixelPosition, midLayerSample,
            uniforms.layout.eclipseGeometry, enableLunarEclipse, -1.0, lunarEclipseUmbraWeight
        );
        const HighCirrusDualCrossingSample rawCirrusSample = evaluateHighCirrusCloudSheet(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters,
            planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
            uniforms.atmosphericOptics, uniforms.layout.eclipseGeometry, enableLunarEclipse
        );
        const HighCirrusDualCrossingSample cirrusSample =
            mergeMidLayerAndCirrusCrossings(midLayerSample, rawCirrusSample);
        const AtmosphericDualCrossingCloudInputs cloudLayers =
            buildOrderedCloudLayersFromDualCrossings(cloudSample, cirrusSample);
        totalInscatter = evaluateAtmosphericShellRadiance(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters,
            planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, totalTransmittance, -1.0,
            uniforms.layout.eclipseGeometry, enableLunarEclipse, true, cloudLayers,
            requestedOccluderRadiusMeters
        );

        const float cloudCombinedTransmittance = cloudSample.nearCrossing.transmittance *
            cloudSample.farCrossing.transmittance * cirrusSample.nearCrossing.transmittance *
            cirrusSample.farCrossing.transmittance;
        cloudPresenceMask = saturate(1.0 - cloudCombinedTransmittance);
        if (!occludedBySolidPlanet) {
            if (cloudSample.nearCrossing.hitCloudDeck && cloudSample.nearCrossing.meanHitDistanceMeters > 0.0) {
                normalizedParallaxDistance =
                    saturate(cloudSample.nearCrossing.meanHitDistanceMeters / volumetricCloudParallaxDistanceScaleMeters);
            } else if (cirrusSample.nearCrossing.hitCloudDeck && cirrusSample.nearCrossing.meanHitDistanceMeters > 0.0) {
                normalizedParallaxDistance =
                    saturate(cirrusSample.nearCrossing.meanHitDistanceMeters / volumetricCloudParallaxDistanceScaleMeters);
            }
        }
    }

    const float3 spectralOpticalDepth = occludedBySolidPlanet
        ? float3(32.0, 32.0, 32.0)
        : clamp(-log(clamp(totalTransmittance, float3(1.0e-7, 1.0e-7, 1.0e-7), float3(1.0, 1.0, 1.0))),
                float3(0.0, 0.0, 0.0), float3(32.0, 32.0, 32.0));
    inscatterOutputTexture.Store(
        threadIdentifier.xy, float4(float3(clampLinearRadianceToSafeHalf3(totalInscatter)), normalizedParallaxDistance)
    );
    opticalDepthOutputTexture.Store(threadIdentifier.xy, float4(spectralOpticalDepth, cloudPresenceMask));
}
