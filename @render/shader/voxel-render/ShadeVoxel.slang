#include "voxel-render/VoxelDisplay.slang"

#include "terrain-light/TerrainLight.slang"

float3 sampleReflectedRadiance(float3 baseReflectance, float roughness, float specularReflectance, float3 normal, float3 towardEye, float3 position) {
    const float3 towardLight = voxelLighting.directionAndIrradiance.xyz;
    const float incidence = saturate(dot(normal, towardLight));
    const float irradiance = voxelLighting.directionAndIrradiance.w;
    if (irradiance == 0 || incidence == 0 || stellarShadow(position)) {
        return float3(0, 0, 0);
    }

    // Modified Phong from Lafortune and Willems, report CW 197, §3.1–3.2. See docs/voxel-render.md.
    const float3 diffuse = (1 - specularReflectance) * inversePi * baseReflectance;
    const float smoothness = 1 - roughness;
    const float exponent = 1 + 127 * smoothness * smoothness;
    const float alignment = saturate(dot(reflect(-towardLight, normal), towardEye));
    const float highlight = dot(normal, towardEye) > 0
        ? specularReflectance * ((exponent + 2) * (0.5 * inversePi)) * pow(alignment, exponent)
        : 0;
    return (diffuse + highlight) * (irradiance * incidence);
}

float3 linearVoxelDisplay(float3 emitted, float3 reflected) {
    // Only stellar paths use the additional display exposure. Keep signed channels until this sum.
    const float3 positiveRadiance = max(0, emitted + voxelLighting.exposureAndTextureSize.w * reflected);
    const float peak = max(positiveRadiance.r, max(positiveRadiance.g, positiveRadiance.b));
    const float halfResponse = voxelLighting.exposureAndTextureSize.x;
    const float scale = max(peak, halfResponse);
    return (positiveRadiance / scale) / (halfResponse / scale + peak / scale);
}

float3 linearVoxelColor(float4 diffuseAndRoughness, float4 emissionAndGloss, float3 normal, float3 towardEye, float3 position) {
    const float3 direct = sampleReflectedRadiance(diffuseAndRoughness.rgb, diffuseAndRoughness.a,
                                                 emissionAndGloss.a, normal, towardEye, position);
    float3 thermal;
    float3 stellar;
    indirectRadiance(position, normal, thermal, stellar);
    const float3 diffuse = (1 - emissionAndGloss.a) * diffuseAndRoughness.rgb;
    return linearVoxelDisplay(emissionAndGloss.rgb + diffuse * thermal, direct + diffuse * stellar);
}

float4 shadeVoxel(float4 diffuseAndRoughness, float4 emissionAndGloss, float3 normal, float3 towardEye, float3 position) {
    return encodeVoxelDisplay(linearVoxelColor(diffuseAndRoughness, emissionAndGloss, normal, towardEye, position));
}
