// Full-screen Reversed-Z far-plane triangle (z = 0.0) reconstructing exact camera view rays in local
// surface (East/Up/South) or Earth-centered orbital coordinates via camera-relative inverse view-projection.

struct SkyDomeUniforms {
    float4x4 cameraRelativeInverseViewProjection;
    float4 sunDirectionAndSolarScale;
    float4 celestialBasisEastOrAxisX;
    float4 celestialBasisUpOrAxisY;
    float4 celestialBasisSouthOrAxisZ;
    float4 atmosphereAndExposure;
    float4 skyAmbientIrradiance;
    float4 sunDirectIrradiance;
    float4 atmosphereObserverPositionAndRadius;
    float4 atmosphericSunDirectionAndPressureScale;
    float4 submergedSunDirection;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<SkyDomeUniforms> skyDomeUniforms : register(b0, space1);
#else
ConstantBuffer<SkyDomeUniforms> skyDomeUniforms;
#endif

struct SkyDomeVertexOutput {
    float4 clipPosition : SV_Position;
    float3 unnormalizedViewRay : TEXCOORD0;
};

[shader("vertex")]
SkyDomeVertexOutput vsMain(uint vertexIdentifier : SV_VertexID) {
    static const float2 kFullScreenTriangleCoordinates[3] = {
        float2(-1.0, -1.0),
        float2( 3.0, -1.0),
        float2(-1.0,  3.0),
    };
    const float2 normalizedDeviceCoordinate = kFullScreenTriangleCoordinates[min(vertexIdentifier, 2u)];

    // Reconstruct ray between Reversed-Z near (z = 1.0) and mid-depth (z = 0.5) planes so both perspective
    // and orthographic projections maintain O(1) condition number even with 20,000 km far planes.
    const float4 nearHomogeneous = mul(
        skyDomeUniforms.cameraRelativeInverseViewProjection,
        float4(normalizedDeviceCoordinate, 1.0, 1.0)
    );
    const float4 midHomogeneous = mul(
        skyDomeUniforms.cameraRelativeInverseViewProjection,
        float4(normalizedDeviceCoordinate, 0.5, 1.0)
    );
    const float3 nearCameraRelativePoint =
        nearHomogeneous.xyz / ((nearHomogeneous.w >= 0.0) ? max(nearHomogeneous.w, 1.0e-7) : min(nearHomogeneous.w, -1.0e-7));
    const float3 midCameraRelativePoint =
        midHomogeneous.xyz / ((midHomogeneous.w >= 0.0) ? max(midHomogeneous.w, 1.0e-7) : min(midHomogeneous.w, -1.0e-7));

    SkyDomeVertexOutput output;
    output.clipPosition = float4(normalizedDeviceCoordinate, 0.0, 1.0); // Exact Reversed-Z far plane
    output.unnormalizedViewRay = midCameraRelativePoint - nearCameraRelativePoint;
    return output;
}
