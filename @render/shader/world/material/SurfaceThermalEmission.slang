#pragma once

float3 evaluateSurfaceThermalEmission(
    float3 rawBlackbody, float magmaSkinBlendWeight, float organicMacroNoise, float surfaceGrainTone,
    bool isSurfaceHorizonPass, float3 geometricNormal, float3 surfaceLocalPosition
) {
    float3 thermalEmissionRadiance = rawBlackbody;
    if (magmaSkinBlendWeight > 0.0) {
        const float3 chromaticity = rawBlackbody / max(rawBlackbody.x, 1.0e-5);
        // Visual look-development log-compressed molten crust modulation for close-up surface magma
        // under AgX 16.5 EV headroom: preserves dark cooled skin vs incandescent cracks.
        const float exposedIntensity = log(1.0 + rawBlackbody.x * 0.32) * 1.35;
        const float skinContrast = lerp(0.30, 1.35, smoothstep(0.18, 0.82, organicMacroNoise));
        // The horizon origin lies on the sphere, one planet radius above its center in anchor coordinates.
        const float slopeCosine = isSurfaceHorizonPass
            ? dot(geometricNormal, normalize(surfaceLocalPosition +
                float3(0.0, worldFragmentUniforms.horizonClipCenterAndPlanetRadius.z, 0.0)))
            : geometricNormal.y;
        const float slopeContrast = 0.60 + 0.65 * saturate(slopeCosine * 0.5 + 0.5);
        const float voxelMagmaMod = clamp(1.0 + (surfaceGrainTone - 1.0) * 1.45, 0.55, 1.45);
        const float moltenColorShift = clamp(skinContrast * slopeContrast * voxelMagmaMod, 0.20, 2.4);
        const float3 magmaHue = float3(
            chromaticity.x,
            chromaticity.y * lerp(0.42, 1.15, saturate(moltenColorShift * 0.7)),
            chromaticity.z * lerp(0.12, 0.85, saturate(moltenColorShift * 0.6))
        );
        const float3 modulatedMagmaRadiance = magmaHue * exposedIntensity * moltenColorShift;
        thermalEmissionRadiance = lerp(rawBlackbody, modulatedMagmaRadiance, magmaSkinBlendWeight);
    }
    return thermalEmissionRadiance;
}
