// Pass 2 of amortized 1/12-azimuth Horizon Panoramic Cache update: high-occupancy 2D parallel shading of visible
// 50-250 km terrain texels (8x8 threadgroups across all GPU cores), evaluating data-driven surface reflectance,
// 4-step spherical planetary self-shadowing, eclipse dimming, molten glow, and LUT-assisted 8-band CIE 1931 spectral
// aerial perspective with exact depth-bounded 3D volumetric clouds & high cirrus whenever the observer or distant
// ridges reach cloud/cirrus altitude (zero extra cost below cloud decks).
// References: Max (1988); Bruneton & Neyret (2008); Hillaire (2020); ISO/CIE 11664-2:2022 (docs/credits.md).
#include "horizon-panorama/HorizonPanoramaAtmosphere.slang"
#include "horizon-panorama/HorizonPanoramaShared.slang"
#include "horizon-panorama/HorizonPanoramaSurfaceShading.slang"
#include "planet-surface/SurfaceCloudAerialPerspective.slang"
#include "terrain-bounce/SampleTerrainBounceRadiance.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> atmosphereDirectTransmittanceTexture : register(t0, space0) : register(s0, space0);
Sampler2D panoramaRadialDistanceTexture : register(t1, space0) : register(s1, space0);
Sampler3D<half4> volumetricCloudShapeTexture : register(t2, space0) : register(s2, space0);
Sampler3D<half4> volumetricCloudDetailTexture : register(t3, space0) : register(s3, space0);
Sampler2D<half4> terrainBounceRadianceTexture : register(t4, space0) : register(s4, space0);
ByteAddressBuffer columnContextClipmap : register(t5, space0);
WTexture2D<float4> panoramaRadianceAndCoverageOutput : register(u0, space1);
ConstantBuffer<HorizonPanoramaUpdateUniforms> updateUniforms : register(b0, space2);
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b1, space2);
ConstantBuffer<SparseSdfGridUniforms> gridUniforms : register(b2, space2);
ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms : register(b3, space2);
#else
// SDL's Metal compute ABI binds uniforms before buffers and sampled textures before writable storage textures.
[[vk::binding(0, 2)]] ConstantBuffer<HorizonPanoramaUpdateUniforms> updateUniforms;
[[vk::binding(1, 2)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(2, 2)]] ConstantBuffer<SparseSdfGridUniforms> gridUniforms;
[[vk::binding(3, 2)]] ConstantBuffer<AtmosphereLookupSamplingUniforms> atmosphereLookupUniforms;
[[vk::binding(0, 0)]] Sampler2D<half4> atmosphereDirectTransmittanceTexture;
[[vk::binding(1, 0)]] Sampler2D panoramaRadialDistanceTexture;
[[vk::binding(2, 0)]] Sampler3D<half4> volumetricCloudShapeTexture;
[[vk::binding(3, 0)]] Sampler3D<half4> volumetricCloudDetailTexture;
[[vk::binding(4, 0)]] Sampler2D<half4> terrainBounceRadianceTexture;
[[vk::binding(5, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(0, 1)]] WTexture2D<float4> panoramaRadianceAndCoverageOutput;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint startColumnIndex = updateUniforms.sliceColumnRangeAndDimensions.x;
    const uint endColumnIndex = updateUniforms.sliceColumnRangeAndDimensions.y;
    const uint widthTexels = updateUniforms.sliceColumnRangeAndDimensions.z;
    const uint heightTexels = updateUniforms.sliceColumnRangeAndDimensions.w;
    const uint columnIndex = startColumnIndex + threadIdentifier.x;
    const uint rowIndex = threadIdentifier.y;
    if (columnIndex >= endColumnIndex || columnIndex >= widthTexels || rowIndex >= heightTexels) {
        return;
    }

    const float2 texelCenterCoordinate = float2((float(columnIndex) + 0.5) / float(max(widthTexels, 1u)),
                                                (float(rowIndex) + 0.5) / float(max(heightTexels, 1u)));
    const float hitRadialDistanceMeters = panoramaRadialDistanceTexture.SampleLevel(texelCenterCoordinate, 0.0).r;
    if (hitRadialDistanceMeters <= 0.0) {
        panoramaRadianceAndCoverageOutput.Store(uint2(columnIndex, rowIndex), float4(0.0, 0.0, 0.0, 0.0));
        return;
    }

    const float3 basisEastUnit = updateUniforms.basisEastAndMinimumElevationRadians.xyz;
    const float minimumElevationRadians = updateUniforms.basisEastAndMinimumElevationRadians.w;
    const float3 basisUpUnit = updateUniforms.basisUpAndMaximumElevationRadians.xyz;
    const float maximumElevationRadians = updateUniforms.basisUpAndMaximumElevationRadians.w;
    const float3 basisSouthUnit = updateUniforms.basisSouthAndInverseElevationSpan.xyz;
    const float outerEndMeters = max(updateUniforms.observerChartAndDistanceRangeMeters.w, 1000.0);
    const float planetRadiusMeters = max(updateUniforms.eyeProjectedAndPlanetRadiusMeters.w, 1.0);
    const float3 observerFromCenterMeters = updateUniforms.observerFromCenterAndFadeStartMeters.xyz;
    const float outerFadeStartMeters = updateUniforms.observerFromCenterAndFadeStartMeters.w;

    const float azimuthRadians = (float(columnIndex) + 0.5) * (horizonPanoramaTwoPi / float(max(widthTexels, 1u)));
    const float elevationRadians = evaluateHorizonPanoramaRowCenterElevationRadians(
        rowIndex, heightTexels, minimumElevationRadians, maximumElevationRadians);
    const float cosineElevation = cos(elevationRadians);
    const float3 viewDirectionFromObserverUnit =
        (basisEastUnit * cos(azimuthRadians) + basisSouthUnit * sin(azimuthRadians)) * cosineElevation +
        basisUpUnit * sin(elevationRadians);

    const float3 hitPointFromCenterMeters =
        observerFromCenterMeters + viewDirectionFromObserverUnit * hitRadialDistanceMeters;
    const float3 hitOutwardUnit = normalize(hitPointFromCenterMeters);
    const float2 hitChartMeters = (hitOutwardUnit.xz / max(hitOutwardUnit.y, 0.05)) * planetRadiusMeters;

    const float3 rawSunDirection = surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float sunDirectionLength = length(rawSunDirection);
    const float3 sunDirectionUnit =
        sunDirectionLength > 1.0e-5 ? (rawSunDirection / sunDirectionLength) : float3(0.0, 1.0, 0.0);

    const float3 surfaceRadiance = evaluateHorizonPanoramaSurfaceRadiance(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfaceUniforms, gridUniforms,
        columnContextClipmap, hitChartMeters, -viewDirectionFromObserverUnit, hitPointFromCenterMeters,
        hitOutwardUnit, planetRadiusMeters);

    float3 airTransmittance = float3(1.0, 1.0, 1.0);
    float3 airInscatter = float3(0.0, 0.0, 0.0);
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    bool mayIntersectCumulus = false;
    bool mayIntersectCirrus = false;
    if (atmospherePressureScale > 0.0 && hitRadialDistanceMeters > 1.0) {
        checkSurfaceForegroundCloudIntersection(
            observerFromCenterMeters, hitPointFromCenterMeters, planetRadiusMeters, surfaceUniforms.atmosphericOptics,
            mayIntersectCumulus, mayIntersectCirrus);
    }
    if (mayIntersectCumulus || mayIntersectCirrus) {
        const float3 chartEastWorld = surfaceUniforms.chartEastWorldAndReserved.xyz;
        const float3 chartUpWorld = surfaceUniforms.chartUpWorldAndReserved.xyz;
        const float3 chartSouthWorld = surfaceUniforms.chartSouthWorldAndReserved.xyz;
        const bool enableLunarEclipse = surfaceUniforms.regionalGeometry.y != 0u;
        const float3 worldViewDirectionUnit = normalize(
            transformChartVectorToPlanetaryWorld(viewDirectionFromObserverUnit, chartEastWorld, chartUpWorld, chartSouthWorld));
        const float3 worldSunDirectionUnit = normalize(
            transformChartVectorToPlanetaryWorld(sunDirectionUnit, chartEastWorld, chartUpWorld, chartSouthWorld));
        const float3 worldObserverPositionMeters =
            transformChartVectorToPlanetaryWorld(observerFromCenterMeters, chartEastWorld, chartUpWorld, chartSouthWorld);
        const EclipseGeometry worldEclipseGeometry = enableLunarEclipse
            ? transformChartEclipseGeometryToWorld(surfaceUniforms.localEclipseGeometry, chartEastWorld, chartUpWorld, chartSouthWorld)
            : (EclipseGeometry)0;
        const float solarLuminosityScale = max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0);
        const float densityScaleHeightMeters = max(surfaceUniforms.solarIrradianceAndLightingOptions.w, 1.0);
        const float solarAngularRadiusRadians = max(surfaceUniforms.localObserverAndSolarRadiusRadians.w, 0.0);
        const float cloudWindDriftSeconds = max(surfaceUniforms.solarIrradianceAndLightingOptions.y, 0.0);

        VolumetricCloudDualCrossingSample cumulusSample;
        cumulusSample.nearCrossing = makeEmptyVolumetricCloudSample();
        cumulusSample.farCrossing = cumulusSample.nearCrossing;
        VolumetricCloudDualCrossingSample midLayerSample = cumulusSample;
        if (mayIntersectCumulus) {
            const float3 worldMoonDirectionUnit = transformChartVectorToPlanetaryWorld(
                surfaceUniforms.localMoonDirectionAndIrradianceScale.xyz, chartEastWorld, chartUpWorld, chartSouthWorld);
            const float lunarEclipseUmbraWeight =
                saturate(surfaceUniforms.cascadeAnchorSurfacePointAndReserved.w) *
                smoothstep(0.0, 0.25, atmospherePressureScale);
            // Sample the exact same 64x64 Terrain-to-Cloud Bounce Radiance Map (and outer fallback) at the cloud-span
            // midpoint as PlanetSurfaceSky so distant 50-250 km horizon clouds match sky & live terrain seamlessly.
            float3 horizonTerrainBounceRadiance = float3(0.0, 0.0, 0.0);
            if (updateUniforms.terrainBounce.originChartAndInverseExtentMeters.w > 0.5 &&
                updateUniforms.terrainBounce.chartEastWorldAndBounceScale.w > 1.0e-4) {
                const PlanetaryRayFrame worldRayFrame =
                    buildPlanetaryRayFrame(worldObserverPositionMeters, worldViewDirectionUnit);
                const float cloudInnerRadiusMeters =
                    planetRadiusMeters + surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.x;
                const float cloudThicknessMeters =
                    surfaceUniforms.atmosphericOptics.cloudDeckAltitudeCoverageAndExtinction.y;
                const ConcentricShellRaySpans cloudSpans = intersectBoundedConcentricSphereShell(
                    worldRayFrame, planetRadiusMeters, cloudInnerRadiusMeters,
                    cloudInnerRadiusMeters + cloudThicknessMeters, 460000.0);
                const float cloudMidpointDistanceMeters = cloudSpans.valid
                    ? clamp(0.5 * (cloudSpans.firstEntryMeters + cloudSpans.firstExitMeters) -
                                worldRayFrame.observerProjectionMeters,
                            0.0, hitRadialDistanceMeters)
                    : (0.5 * hitRadialDistanceMeters);
                const float3 bounceWorldPositionMeters =
                    worldObserverPositionMeters + worldViewDirectionUnit * cloudMidpointDistanceMeters;
                float unusedSurfaceAlbedoLuminance = 0.16;
                horizonTerrainBounceRadiance =
                    sampleTerrainBounceRadianceAtWorldPosition(terrainBounceRadianceTexture, updateUniforms.terrainBounce,
                                                               bounceWorldPositionMeters, unusedSurfaceAlbedoLuminance) *
                    updateUniforms.terrainBounce.chartEastWorldAndBounceScale.w;
            }
            cumulusSample = evaluateVolumetricCloudDeck3D(
                volumetricCloudShapeTexture, volumetricCloudDetailTexture, worldViewDirectionUnit, worldSunDirectionUnit,
                solarLuminosityScale, worldMoonDirectionUnit, surfaceUniforms.localMoonDirectionAndIrradianceScale.w,
                worldObserverPositionMeters, planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
                surfaceUniforms.atmosphericOptics, float2(-1.0, -1.0), midLayerSample,
                worldEclipseGeometry, enableLunarEclipse, hitRadialDistanceMeters, lunarEclipseUmbraWeight,
                horizonTerrainBounceRadiance, cloudWindDriftSeconds);
        }
        HighCirrusDualCrossingSample rawCirrusSample;
        rawCirrusSample.nearCrossing = makeEmptyVolumetricCloudSample();
        rawCirrusSample.farCrossing = rawCirrusSample.nearCrossing;
        if (mayIntersectCirrus) {
            rawCirrusSample = evaluateHighCirrusCloudSheet(
                worldViewDirectionUnit, worldSunDirectionUnit, solarLuminosityScale, worldObserverPositionMeters,
                planetRadiusMeters, densityScaleHeightMeters, solarAngularRadiusRadians,
                surfaceUniforms.atmosphericOptics, worldEclipseGeometry, enableLunarEclipse, hitRadialDistanceMeters,
                cloudWindDriftSeconds);
        }
        const HighCirrusDualCrossingSample cirrusSample =
            mergeMidLayerAndCirrusCrossings(midLayerSample, rawCirrusSample);
        const AtmosphericDualCrossingCloudInputs cloudLayers =
            buildOrderedCloudLayersFromDualCrossings(cumulusSample, cirrusSample);
        airInscatter = evaluateAtmosphericShellRadiance(
            worldViewDirectionUnit, worldSunDirectionUnit, solarLuminosityScale, worldObserverPositionMeters,
            planetRadiusMeters, densityScaleHeightMeters, atmospherePressureScale, solarAngularRadiusRadians,
            surfaceUniforms.atmosphericOptics, airTransmittance, hitRadialDistanceMeters, worldEclipseGeometry,
            enableLunarEclipse, true, cloudLayers);
    } else {
        evaluateHorizonPanoramaAerialPerspective(
            atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfaceUniforms, observerFromCenterMeters,
            viewDirectionFromObserverUnit, sunDirectionUnit, hitRadialDistanceMeters, airTransmittance, airInscatter);
    }

    const float3 resolvedRadiance = max(surfaceRadiance * airTransmittance + airInscatter, float3(0.0, 0.0, 0.0));
    const float farHorizonDissolve = 1.0 - smoothstep(outerFadeStartMeters, outerEndMeters, hitRadialDistanceMeters);
    const float clampedCoverage = saturate(farHorizonDissolve);
    const float3 premultipliedRadiance =
        min(resolvedRadiance * clampedCoverage, float3(horizonPanoramaMaximumHalfFloatRadiance));
    panoramaRadianceAndCoverageOutput.Store(uint2(columnIndex, rowIndex),
                                            float4(premultipliedRadiance, clampedCoverage));
}
