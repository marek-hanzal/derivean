// Layer C Pass 1b Fragment Shader: Additive spherical chord thickness splatting (2 * r * sqrt(1 - u^2 - v^2)) for
// physically based Beer-Lambert volumetric absorption and smooth refractive opacity across 3D fluid sheets.
struct FluidParticleThicknessFragmentInput {
    float4 clipPosition : SV_Position;
    float2 billboardCoordinate : TEXCOORD0;
    float3 centerEyeRelativeMeters : TEXCOORD1;
    float4 sphereMetricsAndThermal : TEXCOORD2;
    float4 dynamicsAndProjection : TEXCOORD3;
};

[shader("fragment")]
half fragmentMain(FluidParticleThicknessFragmentInput input) : SV_Target {
    const float radiusSquared = dot(input.billboardCoordinate, input.billboardCoordinate);
    if (radiusSquared > 1.0) {
        discard;
    }
    const float chordThicknessMeters = 2.0 * max(input.sphereMetricsAndThermal.x, 0.05) * sqrt(max(1.0 - radiusSquared, 0.0));
    return half(clamp(chordThicknessMeters, 0.0, 32.0));
}
