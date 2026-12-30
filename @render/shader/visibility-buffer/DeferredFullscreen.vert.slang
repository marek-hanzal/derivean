#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space1);
#else
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
#endif

struct DeferredFullscreenVertexOutput {
    precise float4 clipPosition : SV_Position;
    float3 eyeRelativeRay : TEXCOORD0;
    nointerpolation float2 nearAndFarPlanesMeters : TEXCOORD1;
    nointerpolation uint2 targetDimensions : TEXCOORD2;
};

// Fullscreen triangle vertex shader for the Single Fullscreen Deferred Surface Shading Pass.
// Reconstructs linear eye-relative perspective rays without per-pixel 4x4 matrix inversion.
[shader("vertex")]
DeferredFullscreenVertexOutput vertexMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 coordinates[3] = {float2(-1.0, -1.0), float2(3.0, -1.0), float2(-1.0, 3.0)};
    const float2 point = coordinates[vertexIdentifier];

    DeferredFullscreenVertexOutput output;
    output.clipPosition = float4(point, 0.0, 1.0);
    output.eyeRelativeRay =
        cameraFrame.viewLookAndNearPlaneMeters.xyz +
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz *
            (point.x - cameraFrame.subPixelJitterNormalizedDeviceAndPixels.x) +
        cameraFrame.viewUpScaledAndReserved.xyz *
            (point.y - cameraFrame.subPixelJitterNormalizedDeviceAndPixels.y);
    output.nearAndFarPlanesMeters =
        float2(cameraFrame.viewLookAndNearPlaneMeters.w, cameraFrame.viewRightScaledAndFarPlaneMeters.w);
    output.targetDimensions = cameraFrame.targetAndViewportDimensions.xy;
    return output;
}
