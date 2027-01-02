// Pass 2 of Frostbite / Wronski Exponential-Depth 3D Froxel Volumetric Fog (160x90x64, RGBA16F):
// Front-to-back analytical energy-conserving prefix-sum integration along all 64 exponential depth slices (1 thread per
// (x, y) ray) with split-slice midpoint smoothing and exact Euclidean rayLengthOverViewZ path-length scaling so
// camera rotation never alters integrated fog brightness or optical depth.
// Reference: Hillaire (SIGGRAPH 2015, Frostbite) (docs/credits.md).
#include "volumetric-fog/VolumetricFogShared.slang"

#ifdef DERIVEAN_DXIL
Sampler3D<half4> sourceFroxelScatteringAndExtinctionTexture : register(t0, space0) : register(s0, space0);
WTexture3D<float4> integratedFroxelVolumeTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<VolumetricFogIntegrateUniforms> integrateUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<VolumetricFogIntegrateUniforms> integrateUniforms;
[[vk::binding(0, 0)]] Sampler3D<half4> sourceFroxelScatteringAndExtinctionTexture;
[[vk::binding(0, 1)]] WTexture3D<float4> integratedFroxelVolumeTexture;
#endif

// Analytical Frostbite energy-conserving Beer-Lambert segment integration for uniform scattering & extinction.
void accumulateAnalyticalVolumetricSegment(float3 scatteringPerMeterRgb, float extinctionPerMeter,
                                           float segmentLengthMeters, inout float3 accumulatedInScatterRgbInOut,
                                           inout float accumulatedTransmittanceInOut) {
    const float clampedExtinction = max(extinctionPerMeter, 0.0);
    const float opticalDepth = clampedExtinction * segmentLengthMeters;
    const float sliceTransmittance = exp(-opticalDepth);
    float3 segmentInScatterRgb;
    if (clampedExtinction > 1.0e-5) {
        segmentInScatterRgb = scatteringPerMeterRgb * ((1.0 - sliceTransmittance) / clampedExtinction);
    } else {
        segmentInScatterRgb = scatteringPerMeterRgb * (segmentLengthMeters * max(1.0 - 0.5 * opticalDepth, 0.0));
    }
    accumulatedInScatterRgbInOut += accumulatedTransmittanceInOut * segmentInScatterRgb;
    accumulatedTransmittanceInOut *= sliceTransmittance;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint3 gridDimensions = integrateUniforms.gridDimensionsAndActiveFlag.xyz;
    if (threadIdentifier.x >= gridDimensions.x || threadIdentifier.y >= gridDimensions.y) {
        return;
    }

    const float2 viewportNormalizedCoordinate =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) / float2(gridDimensions.xy);
    const float3 eyeRelativeRay = reconstructVolumetricFogEyeRelativeRay(cameraFrame, viewportNormalizedCoordinate);
    const float rayLengthOverViewZ = max(length(eyeRelativeRay), 1.0e-5);
    const float inverseDepthSlices = 1.0 / max(float(gridDimensions.z), 1.0);

    float3 accumulatedInScatterRgb = float3(0.0, 0.0, 0.0);
    float accumulatedTransmittance = 1.0;
    float previousSliceBackViewDepthMeters = integrateUniforms.depthDistributionParameters.x;
    float4 previousSliceValue = float4(0.0, 0.0, 0.0, 0.0);

    [loop]
    for (uint sliceIndex = 0u; sliceIndex < gridDimensions.z; ++sliceIndex) {
        const float sliceCenterW = (float(sliceIndex) + 0.5) * inverseDepthSlices;
        const float4 rawSlice = float4(sourceFroxelScatteringAndExtinctionTexture.SampleLevel(
            float3(viewportNormalizedCoordinate, sliceCenterW), 0.0));
        const float3 currentScatteringRgb = max(rawSlice.rgb, float3(0.0, 0.0, 0.0));
        const float currentExtinction = max(rawSlice.a, 0.0);

        const float currentSliceBackViewDepthMeters = volumetricFogSliceIndexToViewDepthMeters(
            integrateUniforms.depthDistributionParameters, sliceIndex, gridDimensions.z, 1.0);
        const float sliceEuclideanThicknessMeters =
            max(currentSliceBackViewDepthMeters - previousSliceBackViewDepthMeters, 0.0) * rayLengthOverViewZ;
        previousSliceBackViewDepthMeters = currentSliceBackViewDepthMeters;

        // Split-slice midpoint integration smooths adjacent slice transitions while remaining strictly energy-conserving.
        const float halfSegmentMeters = 0.5 * sliceEuclideanThicknessMeters;
        const float4 entryMidpoint =
            sliceIndex > 0u ? lerp(previousSliceValue, float4(currentScatteringRgb, currentExtinction), 0.5)
                            : float4(currentScatteringRgb, currentExtinction);
        accumulateAnalyticalVolumetricSegment(entryMidpoint.rgb, entryMidpoint.a, halfSegmentMeters,
                                              accumulatedInScatterRgb, accumulatedTransmittance);
        accumulateAnalyticalVolumetricSegment(currentScatteringRgb, currentExtinction, halfSegmentMeters,
                                              accumulatedInScatterRgb, accumulatedTransmittance);

        previousSliceValue = float4(currentScatteringRgb, currentExtinction);
        const float3 safeInScatter =
            min(max(accumulatedInScatterRgb, float3(0.0, 0.0, 0.0)),
                float3(volumetricFogSafeMaximumHalfRadiance, volumetricFogSafeMaximumHalfRadiance,
                       volumetricFogSafeMaximumHalfRadiance));
        integratedFroxelVolumeTexture.Store(uint3(threadIdentifier.xy, sliceIndex),
                                             float4(safeInScatter, saturate(accumulatedTransmittance)));
    }
}
