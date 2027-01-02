// Compute atmospheric shell + multi-layer 3D volumetric cloud raymarcher supporting both full-layer bootstrap
// (frame 0 / camera cut / optics change) and 2x2 Bayer dispersed-dot (1/4 pixel/frame) steady-state evaluation.
// Outputs linear HDR inscatter (.rgb) + normalized transmittance-weighted cloud parallax distance (.a; 0.0 strictly
// for solid-planet occlusion, [0.001, 0.995] for hit clouds, 1.0 for clear sky) and spectral optical depth (.rgb) +
// cloud presence mask (.a) for zero-checkerboard, zero-ghosting temporal reprojection.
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
        : min(threadIdentifier.x * 2u + temporalUniforms.bayerOffsetBootstrapAndFrameIndex.x, fullWidthPixels - 1u);
    const uint targetPixelY = fullResolutionBootstrap
        ? threadIdentifier.y
        : min(threadIdentifier.y * 2u + temporalUniforms.bayerOffsetBootstrapAndFrameIndex.y, fullHeightPixels - 1u);

    const float horizonScissorHeightPixels = temporalUniforms.scissorHistoryAndBlendParameters.x;
    if (horizonScissorHeightPixels > 0.5 && float(targetPixelY) >= horizonScissorHeightPixels) {
        inscatterOutputTexture.Store(threadIdentifier.xy, float4(0.0, 0.0, 0.0, -1.0));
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
    float normalizedParallaxDistance = deeplyOccludedBySolidPlanet ? -1.0 : (occludedBySolidPlanet ? 0.0 : 1.0);
    float cloudPresenceMask = 0.0;

    if (atmospherePressureScale > 0.0 && !deeplyOccludedBySolidPlanet) {
        const float3 sunDirectionUnit = uniforms.layout.sunDirectionAndIrradianceScale.xyz;
        const float solarLuminosityScale = uniforms.layout.sunDirectionAndIrradianceScale.w;
        const float densityScaleHeightMeters = uniforms.atmosphericShellParameters.y;
        const float solarAngularRadiusRadians = asin(clamp(uniforms.layout.solarDiscAndEclipseModes.x, 0.0, 1.0));
        const bool enableLunarEclipse = uniforms.layout.solarDiscAndEclipseModes.w > 0.5;
        const float lunarEclipseUmbraWeight = uniforms.worldUp.w * smoothstep(0.0, 0.25, atmospherePressureScale);
        const float2 ditherPixelPosition = float2(float(targetPixelX), float(targetPixelY));
        const float cloudWindDriftSeconds = temporalUniforms.previousWorldLookAndReserved.w;
        const float temporalDitherPhaseOffset = (temporalUniforms.previousWorldUpAndReserved.w > 0.5)
            ? frac(float(temporalUniforms.bayerOffsetBootstrapAndFrameIndex.w & 63u) * 0.61803398875)
            : 0.0;
        // Match terrain foreground volumetric cloud angular footprint (0.0015 rad) identically so sky and mountain
        // silhouettes share exact MIP selection with zero horizon seam across any viewport resolution.
        static const float pixelAngularRadians = 0.0015;

        VolumetricCloudDualCrossingSample midLayerSample;
        const VolumetricCloudDualCrossingSample cloudSample = evaluateMultiLayerVolumetricClouds3D(
            volumetricCloudShapeTexture, volumetricCloudDetailTexture, terrainBounceRadianceTexture, bounceUniforms,
            volumetricCloudAdvectionDensityTexture, advectionUniforms, volumetricBeerShadowBuffer,
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale,
            uniforms.layout.moonDirectionAndAngularRadius.xyz, uniforms.worldRight.w,
            observerPositionMeters, planetRadiusMeters, densityScaleHeightMeters,
            solarAngularRadiusRadians, uniforms.atmosphericOptics, ditherPixelPosition, midLayerSample,
            uniforms.layout.eclipseGeometry, enableLunarEclipse, -1.0, lunarEclipseUmbraWeight,
            cloudWindDriftSeconds, temporalDitherPhaseOffset, pixelAngularRadians
        );
        const HighCirrusDualCrossingSample rawCirrusSample = evaluateHighCirrusCloudSheet(
            viewDirectionUnit, sunDirectionUnit, solarLuminosityScale, observerPositionMeters,
            planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
            uniforms.atmosphericOptics, uniforms.layout.eclipseGeometry, enableLunarEclipse, -1.0,
            cloudWindDriftSeconds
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
            // Compute true transmittance-weighted parallax cloud hit distance across all layers (near/far low cumulus,
            // mid altocumulus, and high cirrus) so temporal motion vectors never snap to infinity on thin cloud rims.
            float weightedDistanceSum = 0.0;
            float distanceWeightSum = 0.0;
            float remainingTransmittance = 1.0;
            if (cloudSample.nearCrossing.hitCloudDeck && cloudSample.nearCrossing.meanHitDistanceMeters > 0.0) {
                const float layerWeight = remainingTransmittance * saturate(1.0 - cloudSample.nearCrossing.transmittance);
                weightedDistanceSum += layerWeight * cloudSample.nearCrossing.meanHitDistanceMeters;
                distanceWeightSum += layerWeight;
                remainingTransmittance *= cloudSample.nearCrossing.transmittance;
            }
            if (cloudSample.farCrossing.hitCloudDeck && cloudSample.farCrossing.meanHitDistanceMeters > 0.0) {
                const float layerWeight = remainingTransmittance * saturate(1.0 - cloudSample.farCrossing.transmittance);
                weightedDistanceSum += layerWeight * cloudSample.farCrossing.meanHitDistanceMeters;
                distanceWeightSum += layerWeight;
                remainingTransmittance *= cloudSample.farCrossing.transmittance;
            }
            if (cirrusSample.nearCrossing.hitCloudDeck && cirrusSample.nearCrossing.meanHitDistanceMeters > 0.0) {
                const float layerWeight = remainingTransmittance * saturate(1.0 - cirrusSample.nearCrossing.transmittance);
                weightedDistanceSum += layerWeight * cirrusSample.nearCrossing.meanHitDistanceMeters;
                distanceWeightSum += layerWeight;
                remainingTransmittance *= cirrusSample.nearCrossing.transmittance;
            }
            if (cirrusSample.farCrossing.hitCloudDeck && cirrusSample.farCrossing.meanHitDistanceMeters > 0.0) {
                const float layerWeight = remainingTransmittance * saturate(1.0 - cirrusSample.farCrossing.transmittance);
                weightedDistanceSum += layerWeight * cirrusSample.farCrossing.meanHitDistanceMeters;
                distanceWeightSum += layerWeight;
            }
            if (distanceWeightSum > 1.0e-4) {
                const float meanCloudDistanceMeters = weightedDistanceSum / distanceWeightSum;
                normalizedParallaxDistance =
                    clamp(meanCloudDistanceMeters / volumetricCloudParallaxDistanceScaleMeters, 0.001, 0.995);
            } else {
                normalizedParallaxDistance = 1.0;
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
