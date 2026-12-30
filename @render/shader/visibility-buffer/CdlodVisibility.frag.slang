struct CdlodVisibilityFragmentInput {
    nointerpolation uint packedChannelAndDrawHeader : TEXCOORD0;
    float3 eyeRelativePointMeters : TEXCOORD1;
    nointerpolation float bandACutoutRadiusMeters : TEXCOORD2;
};

// Writes portable 64-bit Visibility Buffer payload (R32G32_UINT) for CDLOD terrain while discarding pixels strictly
// inside the GPU Sparse SDF Band A cutout sphere so 2.5D heightfield geometry never blocks 3D overhangs or arches.
[shader("fragment")]
uint2 fragmentMain(CdlodVisibilityFragmentInput input, uint primitiveIdentifier : SV_PrimitiveID) : SV_Target {
    if (input.bandACutoutRadiusMeters > 0.0) {
        const float squaredEyeDistanceMeters = dot(input.eyeRelativePointMeters, input.eyeRelativePointMeters);
        if (squaredEyeDistanceMeters < input.bandACutoutRadiusMeters * input.bandACutoutRadiusMeters) {
            discard;
        }
    }
    return uint2(input.packedChannelAndDrawHeader, primitiveIdentifier);
}
