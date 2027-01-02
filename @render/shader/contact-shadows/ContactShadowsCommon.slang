#pragma once

// Shared Screen-Space Contact Shadows and Bent Normals constants, uniforms, and octahedral unorm8 packing.
// References: Jimenez et al. (2016) GTAO / Bent Normals; Klehm et al. (2011) Bent Normals; Jiménez (2014) IGN;
// Cigolle et al. (2014) Octahedral Normal Encoding. See docs/credits.md.

#include "world/OctahedralNormalEncoding.slang"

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
    return encodeOctahedralNormalUnorm8x2(unitNormal);
}

float3 decodeOctahedralNormalUnorm2(float2 encodedUnorm2) {
    return decodeOctahedralNormalUnorm8x2(encodedUnorm2);
}
