struct VoxelPassLighting {
    float4 directionAndIrradiance;
    float4 exposureAndTextureSize;
    float4 towardCamera;
};

[[vk::binding(0, 3)]] ConstantBuffer<VoxelPassLighting> voxelLighting : register(b0, space3);

float3 sampleReflectedRadiance(float3 baseReflectance, float roughness, float specularReflectance, float3 normal, float3 towardEye) {
    const float3 towardLight = voxelLighting.directionAndIrradiance.xyz;
    const float incidence = saturate(dot(normal, towardLight));
    const float irradiance = voxelLighting.directionAndIrradiance.w;
    if (irradiance == 0 || incidence == 0) {
        return float3(0, 0, 0);
    }

    // Modified Phong from Lafortune and Willems, report CW 197, §3.1–3.2. See docs/voxel-render.md.
    static const float inversePi = 0.3183098861837907;
    const float3 diffuse = (1 - specularReflectance) * inversePi * baseReflectance;
    const float smoothness = 1 - roughness;
    const float exponent = 1 + 127 * smoothness * smoothness;
    const float alignment = saturate(dot(reflect(-towardLight, normal), towardEye));
    const float highlight = dot(normal, towardEye) > 0
        ? specularReflectance * ((exponent + 2) * (0.5 * inversePi)) * pow(alignment, exponent)
        : 0;
    return (diffuse + highlight) * (irradiance * incidence);
}

float3 encodeDisplayColor(float3 radiance, float halfResponse) {
    // Match the thermal globe's peak response and IEC sRGB encoding into a plain UNORM target.
    const float3 positiveRadiance = max(0, radiance);
    const float peak = max(positiveRadiance.r, max(positiveRadiance.g, positiveRadiance.b));
    const float scale = max(peak, halfResponse);
    const float3 linear = (positiveRadiance / scale) / (halfResponse / scale + peak / scale);
    return select(linear <= 0.0031308, 12.92 * linear, 1.055 * pow(linear, 1.0 / 2.4) - 0.055);
}

float4 displayVoxel(float3 emitted, float3 reflected) {
    // Display exposure affects reflection only. Keep signed emission until after the sum.
    const float3 radiance = emitted + voxelLighting.exposureAndTextureSize.w * reflected;
    return float4(encodeDisplayColor(radiance, voxelLighting.exposureAndTextureSize.x), 1);
}

float4 shadeVoxel(float4 diffuseAndRoughness, float4 emissionAndGloss, float3 normal, float3 towardEye) {
    const float3 reflected = sampleReflectedRadiance(diffuseAndRoughness.rgb, diffuseAndRoughness.a,
                                                    emissionAndGloss.a, normal, towardEye);
    return displayVoxel(emissionAndGloss.rgb, reflected);
}
