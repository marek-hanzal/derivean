#include "voxel-render/VoxelPassVaryings.slang"

struct VoxelPassLighting {
    float4 directionAndIrradiance;
    float4 exposureAndTextureSize;
    float4 towardCamera;
};

[[vk::binding(0, 3)]] ConstantBuffer<VoxelPassLighting> voxelLighting : register(b0, space3);
[[vk::binding(0, 2)]] Sampler2D voxelMaterial : register(t0, space2) : register(s0, space2);

float3 sampleReflectedRadiance(float3 baseReflectance, float roughness, float specularReflectance, float3 normal) {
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
    const float3 towardEye = voxelLighting.towardCamera.xyz;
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

[shader("fragment")]
float4 fragmentMain(VoxelPassVaryings input) : SV_Target {
    const uint texel = (input.faceAndMaterial >> 3) * 2;
    const uint textureWidth = uint(voxelLighting.exposureAndTextureSize.y);
    const float2 inverseTextureSize = float2(1.0 / textureWidth, voxelLighting.exposureAndTextureSize.z);
    const float2 texelCenter = float2(texel % textureWidth, texel / textureWidth) + 0.5;
    const float4 diffuseAndRoughness = voxelMaterial.SampleLevel(texelCenter * inverseTextureSize, 0);
    const float4 emissionAndGloss = voxelMaterial.SampleLevel((texelCenter + float2(1, 0)) * inverseTextureSize, 0);
    const float3 reflected = sampleReflectedRadiance(diffuseAndRoughness.rgb, diffuseAndRoughness.a,
                                                    emissionAndGloss.a, voxelFaceNormal(input.faceAndMaterial & 7));
    // Match the globe's dual exposure after reflection. Only the combined image is gamut clipped.
    const float reflectionExposure = voxelLighting.exposureAndTextureSize.w;
    const float3 exposed = emissionAndGloss.rgb + reflectionExposure * reflected;
    return float4(encodeDisplayColor(exposed, voxelLighting.exposureAndTextureSize.x), 1);
}
