// Instanced 32x32 TBDR-aligned screen-space tile quad vertex shader driven by GPU-classified indirect draw commands.
// Supports both full-resolution 1x1 bins (0..5, 12) and half-resolution 2x2 coarse VRS shading bins (6..11) with
// exact pixel-center eye-relative ray alignment so every coarse sample matches its full-resolution (2x, 2y) pixel.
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
    nointerpolation uint2 viewportOrigin : TEXCOORD4;
    nointerpolation uint2 tileCoordinate : TEXCOORD5;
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
    const bool coarseHalfResolutionMode = (tileDispatchUniforms.dispatchRangeAndTileSize.z != 0u);

    const uint2 viewportExtentUint = max(cameraFrame.viewportExtentAndReserved.xy, uint2(1u, 1u));
    const float2 viewportExtent = float2(viewportExtentUint);
    const float2 inverseViewportExtent = cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 minimumLocalPixel = float2(tileCoordinate * tileSizePixels);
    const float2 maximumLocalPixel = min(minimumLocalPixel + float2(float(tileSizePixels), float(tileSizePixels)),
                                         viewportExtent);

    static const float2 cornerSelectors[6] = {
        float2(0.0, 0.0), float2(1.0, 0.0), float2(0.0, 1.0),
        float2(1.0, 0.0), float2(1.0, 1.0), float2(0.0, 1.0),
    };
    const float2 selector = cornerSelectors[vertexIdentifier];

    float2 clipNormalizedDevicePoint = float2(0.0, 0.0);
    float2 rayNormalizedDevicePoint = float2(0.0, 0.0);
    if (coarseHalfResolutionMode) {
        // Half-resolution 2x2 coarse VRS pass: rasterize 16x16 half-res pixels while offsetting eyeRelativeRay by
        // -0.5 full-res pixels so half-res fragment (gx + 0.5, gy + 0.5) evaluates exact pixel center (2*gx + 0.5, 2*gy + 0.5).
        const float2 halfViewportExtent = float2(max((viewportExtentUint + uint2(1u, 1u)) >> 1u, uint2(1u, 1u)));
        const float2 inverseHalfViewportExtent = float2(1.0, 1.0) / halfViewportExtent;
        const float halfTileSizePixels = float(max(tileSizePixels >> 1u, 1u));
        const float2 minimumHalfPixel = float2(tileCoordinate) * halfTileSizePixels;
        const float2 maximumHalfPixel = minimumHalfPixel + float2(halfTileSizePixels, halfTileSizePixels);

        const float clipMinimumX = minimumHalfPixel.x * inverseHalfViewportExtent.x * 2.0 - 1.0;
        const float clipMaximumX = maximumHalfPixel.x * inverseHalfViewportExtent.x * 2.0 - 1.0;
        const float clipTopY = 1.0 - minimumHalfPixel.y * inverseHalfViewportExtent.y * 2.0;
        const float clipBottomY = 1.0 - maximumHalfPixel.y * inverseHalfViewportExtent.y * 2.0;
        clipNormalizedDevicePoint = float2(lerp(clipMinimumX, clipMaximumX, selector.x),
                                           lerp(clipBottomY, clipTopY, selector.y));

        const float2 rayMinimumLocalPixel = minimumLocalPixel - float2(0.5, 0.5);
        const float2 rayMaximumLocalPixel = minimumLocalPixel + float2(float(tileSizePixels) - 0.5,
                                                                       float(tileSizePixels) - 0.5);
        const float rayMinimumX = rayMinimumLocalPixel.x * inverseViewportExtent.x * 2.0 - 1.0;
        const float rayMaximumX = rayMaximumLocalPixel.x * inverseViewportExtent.x * 2.0 - 1.0;
        const float rayTopY = 1.0 - rayMinimumLocalPixel.y * inverseViewportExtent.y * 2.0;
        const float rayBottomY = 1.0 - rayMaximumLocalPixel.y * inverseViewportExtent.y * 2.0;
        rayNormalizedDevicePoint = float2(lerp(rayMinimumX, rayMaximumX, selector.x),
                                          lerp(rayBottomY, rayTopY, selector.y));
    } else {
        const float normalizedDeviceMinimumX = minimumLocalPixel.x * inverseViewportExtent.x * 2.0 - 1.0;
        const float normalizedDeviceMaximumX = maximumLocalPixel.x * inverseViewportExtent.x * 2.0 - 1.0;
        const float normalizedDeviceTopY = 1.0 - minimumLocalPixel.y * inverseViewportExtent.y * 2.0;
        const float normalizedDeviceBottomY = 1.0 - maximumLocalPixel.y * inverseViewportExtent.y * 2.0;
        clipNormalizedDevicePoint = float2(lerp(normalizedDeviceMinimumX, normalizedDeviceMaximumX, selector.x),
                                           lerp(normalizedDeviceBottomY, normalizedDeviceTopY, selector.y));
        rayNormalizedDevicePoint = clipNormalizedDevicePoint;
    }

    DeferredTileQuadVertexOutput output;
    output.clipPosition = float4(clipNormalizedDevicePoint, 0.0, 1.0);
    output.eyeRelativeRay =
        cameraFrame.viewLookAndNearPlaneMeters.xyz +
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * rayNormalizedDevicePoint.x +
        cameraFrame.viewUpScaledAndReserved.xyz * rayNormalizedDevicePoint.y;
    output.nearAndFarPlanesMeters =
        float2(cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);
    output.targetDimensions = cameraFrame.targetAndViewportDimensions.xy;
    output.packedTileMetadata = unpackDeferredClassifiedTileMetadata(packedRecord);
    output.viewportOrigin = cameraFrame.targetAndViewportDimensions.zw;
    output.tileCoordinate = tileCoordinate;
    return output;
}
