// Pass 2 of amortized 1/12-azimuth Horizon Panoramic Cache update: high-occupancy 2D parallel shading of visible
// 50-250 km terrain texels (8x8 threadgroups across all GPU cores), evaluating data-driven surface reflectance,
// 4-step spherical planetary self-shadowing, eclipse dimming, molten glow, and 4-step LUT-assisted 6-band CIE 1931
// spectral aerial perspective matching PlanetSurfaceSky seamlessly.
// References: Max (1988); Bruneton & Neyret (2008); Hillaire (2020); ISO/CIE 11664-2:2022 (docs/credits.md).
#include "horizon-panorama/HorizonPanoramaAtmosphere.slang"
#include "horizon-panorama/HorizonPanoramaShared.slang"
#include "horizon-panorama/HorizonPanoramaSurfaceShading.slang"

#ifdef DERIVEAN_DXIL
Sampler2D<half4> atmosphereDirectTransmittanceTexture : register(t0, space0) : register(s0, space0);
Sampler2D panoramaRadialDistanceTexture : register(t1, space0) : register(s1, space0);
ByteAddressBuffer columnContextClipmap : register(t2, space0);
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
[[vk::binding(2, 0)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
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
    evaluateHorizonPanoramaAerialPerspective(
        atmosphereDirectTransmittanceTexture, atmosphereLookupUniforms, surfaceUniforms, observerFromCenterMeters,
        viewDirectionFromObserverUnit, sunDirectionUnit, hitRadialDistanceMeters, airTransmittance, airInscatter);

    const float3 resolvedRadiance = max(surfaceRadiance * airTransmittance + airInscatter, float3(0.0, 0.0, 0.0));
    const float farHorizonDissolve = 1.0 - smoothstep(outerFadeStartMeters, outerEndMeters, hitRadialDistanceMeters);
    const float clampedCoverage = saturate(farHorizonDissolve);
    const float3 premultipliedRadiance =
        min(resolvedRadiance * clampedCoverage, float3(horizonPanoramaMaximumHalfFloatRadiance));
    panoramaRadianceAndCoverageOutput.Store(uint2(columnIndex, rowIndex),
                                            float4(premultipliedRadiance, clampedCoverage));
}
