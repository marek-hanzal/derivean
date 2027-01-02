// Instanced 32x32 TBDR-aligned screen-space tile quad vertex shader driven by GPU-classified indirect draw commands.
// Maps each classified tile to exact viewport-clamped normalized device bounds and forwards tile-uniform metadata flat.
#include "visibility-buffer/WaveTileClassificationCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space1);
ConstantBuffer<DeferredTileDispatchUniforms> tileDispatchUniforms : register(b1, space1);
ByteAddressBuffer classifiedTileRecords : register(t0, space0);
#else
[[vk::binding(0, 1)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 1)]] ConstantBuffer<DeferredTileDispatchUniforms> tileDispatchUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> classifiedTileRecords;
#endif

struct DeferredTileQuadVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
    nointerpolation uint packedTileMetadata : TEXCOORD3;
};

uint loadClassifiedTileRecord(uint recordIndex) {
#ifdef DERIVEAN_DXIL
    return classifiedTileRecords.Load(recordIndex * 4u);
#else
    return classifiedTileRecords[recordIndex];
#endif
}

[shader("vertex")]
DeferredTileQuadVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID, uint instanceIdentifier : SV_InstanceID) {
    const uint recordIndex = tileDispatchUniforms.dispatchRangeAndTileSize.x + instanceIdentifier;
    const uint packedRecord = loadClassifiedTileRecord(recordIndex);
    const uint2 tileCoordinate = unpackDeferredClassifiedTileCoordinate(packedRecord);
    const uint tileSizePixels = max(tileDispatchUniforms.dispatchRangeAndTileSize.y, 1u);

    const float2 viewportExtent = float2(max(cameraFrame.viewportExtentAndReserved.xy, uint2(1u, 1u)));
    const float2 inverseViewportExtent = cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 minimumLocalPixel = float2(tileCoordinate * tileSizePixels);
    const float2 maximumLocalPixel = min(minimumLocalPixel + float2(float(tileSizePixels), float(tileSizePixels)),
                                         viewportExtent);

    const float normalizedDeviceMinimumX = minimumLocalPixel.x * inverseViewportExtent.x * 2.0 - 1.0;
    const float normalizedDeviceMaximumX = maximumLocalPixel.x * inverseViewportExtent.x * 2.0 - 1.0;
    const float normalizedDeviceTopY = 1.0 - minimumLocalPixel.y * inverseViewportExtent.y * 2.0;
    const float normalizedDeviceBottomY = 1.0 - maximumLocalPixel.y * inverseViewportExtent.y * 2.0;

    static const float2 cornerSelectors[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(0.0, 1.0),
        float2(1.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0),
    };
    const float2 selector = cornerSelectors[vertexIdentifier];
    const float2 normalizedDevicePoint = float2(
        lerp(normalizedDeviceMinimumX, normalizedDeviceMaximumX, selector.x),
        lerp(normalizedDeviceBottomY, normalizedDeviceTopY, selector.y));

    DeferredTileQuadVertexOutput output;
    output.clipPosition = float4(normalizedDevicePoint, 0.0, 1.0);
    output.eyeRelativeRay =
        cameraFrame.viewLookAndNearPlaneMeters.xyz +
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevicePoint.x +
        cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevicePoint.y;
    output.nearAndFarPlanesMeters =
        float2(cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);
    output.targetDimensions = cameraFrame.targetAndViewportDimensions.xy;
    output.packedTileMetadata = unpackDeferredClassifiedTileMetadata(packedRecord);
    return output;
}
