#pragma once

// 4-tap rotated Poisson PCF shadow cascade lookup (Reeves et al. 1987; Zhang et al. 2006).
// Filter radius scale (1.15 texels) matches kShadowPcfDepthBiasTexelFactor in ShadowCascadeBuilder.cpp
// (max radial sample offset = 1.15 * sqrt(0.75^2 + 0.35^2) = 0.9518 texels).
static const float kShadowPcfFilterScaleTexels = 1.15;

float sampleShadowCascade(Sampler2D shadowTex, float4 lightClip, float texelSize, float depthBias) {
    const float3 ndc = lightClip.xyz / max(abs(lightClip.w), 1.0e-6);
    const float2 uv = float2(ndc.x * 0.5 + 0.5, 0.5 - ndc.y * 0.5);
    if (uv.x < 0.002 || uv.x > 0.998 || uv.y < 0.002 || uv.y > 0.998 || ndc.z <= 0.0 || ndc.z >= 1.0) {
        return 1.0;
    }
    static const float2 kPoissonOffsets[4] = {
        float2(-0.75, -0.35),
        float2( 0.35, -0.75),
        float2( 0.75,  0.35),
        float2(-0.35,  0.75),
    };
    float lit = 0.0;
    [unroll]
    for (int i = 0; i < 4; ++i) {
        const float shadowDepth = shadowTex.SampleLevel(uv + kPoissonOffsets[i] * (texelSize * kShadowPcfFilterScaleTexels), 0.0).r;
        // Standard ortho depth [0..1]: smaller z is closer to the Sun.
        lit += (ndc.z <= shadowDepth + depthBias) ? 1.0 : 0.0;
    }
    return lit * 0.25;
}

float evaluateSunShadow(float3 surfaceLocalPos, float3 geometricNormal, float3 sunDirection, float viewRangeMeters) {
    if (shadowFragmentUniforms.shadowParams.z < 0.5 || worldFragmentUniforms.shadingDirection.w <= -0.016) {
        return 1.0;
    }
    // Slope-scaled normal offset [m] tied to cascade texel geometry in ShadowCascadeBuilder.cpp:
    //   - Floor 0.0625 m = 0.5 * 0.125 m D0 voxel size (prevents stepped-voxel sidewall self-shadowing).
    //   - Range slope 0.0014 m/m ~= 1.22 * (2.36 * viewRange / 2048) shadow texels across cascade splits.
    //   - Ceiling 17.7 m = 1.25 * 14.16 m Cascade 3 texel width.
    static const float kShadowNormalOffsetMinimumMeters = 0.0625;
    static const float kShadowNormalOffsetPerRangeMeter = 0.0014;
    static const float kShadowNormalOffsetMaximumMeters = 17.7;
    const float ndlRaw = saturate(dot(geometricNormal, sunDirection));
    const float slopeScale = 1.0 - 0.55 * ndlRaw;
    const float normalBias = clamp(
        kShadowNormalOffsetMinimumMeters + viewRangeMeters * kShadowNormalOffsetPerRangeMeter,
        kShadowNormalOffsetMinimumMeters,
        kShadowNormalOffsetMaximumMeters
    ) * slopeScale;
    const float4 p4 = float4(surfaceLocalPos + geometricNormal * normalBias, 1.0);

    const float texel = shadowFragmentUniforms.shadowParams.x;
    const float s0 = shadowFragmentUniforms.cascadeSplitsMeters.x;
    const float s1 = shadowFragmentUniforms.cascadeSplitsMeters.y;
    const float s2 = shadowFragmentUniforms.cascadeSplitsMeters.z;
    const float s3 = shadowFragmentUniforms.cascadeSplitsMeters.w;

    if (viewRangeMeters < s0) {
        float a = sampleShadowCascade(
            shadowMap0, mul(shadowFragmentUniforms.lightViewProjectionMatrices[0], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.x
        );
        const float blend = smoothstep(s0 * 0.88, s0, viewRangeMeters);
        if (blend > 0.001) {
            const float b = sampleShadowCascade(
                shadowMap1, mul(shadowFragmentUniforms.lightViewProjectionMatrices[1], p4),
                texel, shadowFragmentUniforms.cascadeDepthBiases.y
            );
            a = lerp(a, b, blend);
        }
        return a;
    } else if (viewRangeMeters < s1) {
        float a = sampleShadowCascade(
            shadowMap1, mul(shadowFragmentUniforms.lightViewProjectionMatrices[1], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.y
        );
        const float blend = smoothstep(s1 * 0.88, s1, viewRangeMeters);
        if (blend > 0.001) {
            const float b = sampleShadowCascade(
                shadowMap2, mul(shadowFragmentUniforms.lightViewProjectionMatrices[2], p4),
                texel, shadowFragmentUniforms.cascadeDepthBiases.z
            );
            a = lerp(a, b, blend);
        }
        return a;
    } else if (viewRangeMeters < s2) {
        float a = sampleShadowCascade(
            shadowMap2, mul(shadowFragmentUniforms.lightViewProjectionMatrices[2], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.z
        );
        const float blend = smoothstep(s2 * 0.88, s2, viewRangeMeters);
        if (blend > 0.001) {
            const float b = sampleShadowCascade(
                shadowMap3, mul(shadowFragmentUniforms.lightViewProjectionMatrices[3], p4),
                texel, shadowFragmentUniforms.cascadeDepthBiases.w
            );
            a = lerp(a, b, blend);
        }
        return a;
    } else if (viewRangeMeters < s3) {
        const float a = sampleShadowCascade(
            shadowMap3, mul(shadowFragmentUniforms.lightViewProjectionMatrices[3], p4),
            texel, shadowFragmentUniforms.cascadeDepthBiases.w
        );
        return lerp(a, 1.0, smoothstep(s3 * 0.88, s3, viewRangeMeters));
    }
    return 1.0;
}
