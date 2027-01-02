#pragma once

// Shared Screen-Space Contact Shadows and Bent Normals constants, uniforms, and octahedral unorm8 packing.
// References: Jimenez et al. (2016) GTAO / Bent Normals; Klehm et al. (2011) Bent Normals; Jiménez (2014) IGN.
// See docs/credits.md.

struct ContactShadowsUniforms {
    float4x4 viewProjection;
    // xyz: local sun direction unit vector in chart space, w: maximum distance [m] where contact shadows fade out.
    float4 sunDirectionAndFadeEndMeters;
    // x: rayLengthScale (fraction of linear view depth), y: thicknessScale (fraction of linear view depth),
    // z: bentNormalWorldRadiusMeters, w: enabledFlags (bit 0 = contact shadows, bit 1 = bent normals).
    float4 contactShadowParameters;
    // xyz: reserved radial up hint, w: sunAboveHorizonFactor [0..1].
    float4 radialUpAndSunHorizonFactor;
};

float2 encodeOctahedralNormalUnorm2(float3 unitNormal) {
    const float componentAbsoluteSum = abs(unitNormal.x) + abs(unitNormal.y) + abs(unitNormal.z);
    float3 projected = componentAbsoluteSum > 1.0e-7 ? (unitNormal / componentAbsoluteSum) : float3(0.0, 1.0, 0.0);
    float2 octahedral = projected.xz;
    if (projected.y < 0.0) {
        octahedral = (1.0 - abs(octahedral.yx)) *
                     float2(octahedral.x >= 0.0 ? 1.0 : -1.0, octahedral.y >= 0.0 ? 1.0 : -1.0);
    }
    return saturate(octahedral * 0.5 + 0.5);
}

float3 decodeOctahedralNormalUnorm2(float2 encodedUnorm2) {
    const float2 octahedral = clamp(encodedUnorm2 * 2.0 - 1.0, float2(-1.0, -1.0), float2(1.0, 1.0));
    float3 normal = float3(octahedral.x, 1.0 - abs(octahedral.x) - abs(octahedral.y), octahedral.y);
    if (normal.y < 0.0) {
        const float2 folded = (1.0 - abs(normal.zx)) *
                              float2(normal.x >= 0.0 ? 1.0 : -1.0, normal.z >= 0.0 ? 1.0 : -1.0);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    return normalize(normal);
}
