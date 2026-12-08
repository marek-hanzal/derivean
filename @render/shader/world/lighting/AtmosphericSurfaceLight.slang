#pragma once

// Physical 3-lobe hemisphere sky fill + sunlit ground bounce + shadowed direct sunlight (original DeRivean Atmosphere.slang).
float3 evaluateAtmosphericSurfaceLight(
    float3 shadingNormal,
    float3 sunDirection,
    float openOcclusion,
    float shadowLit,
    out float directSunDotOut
) {
    const float ndl = max(dot(shadingNormal, sunDirection), 0.0);
    directSunDotOut = ndl;
    const float sunHorizLen = length(sunDirection.xz);
    const float2 sunXZ = (sunHorizLen > 1.0e-4) ? (sunDirection.xz / sunHorizLen) : float2(1.0, 0.0);
    const float sideWeight = dot(shadingNormal.xz, sunXZ) * 0.5 + 0.5;
    const float3 horizonSky = lerp(
        worldFragmentUniforms.skyAntiRadiance.xyz,
        worldFragmentUniforms.skySideRadiance.xyz,
        sideWeight
    );
    const float3 skyHemisphere = lerp(
        horizonSky,
        worldFragmentUniforms.skyAmbientRadiance.xyz,
        smoothstep(0.0, 0.85, max(shadingNormal.y, 0.0))
    );
    const float upFactor = saturate(shadingNormal.y * 0.5 + 0.5);
    const float3 ambient =
        (skyHemisphere * upFactor + worldFragmentUniforms.groundBounceRadiance.xyz * (1.0 - upFactor)) * openOcclusion;
    const float3 direct = worldFragmentUniforms.sunDirectRadiance.xyz * (ndl * shadowLit);
    return ambient + direct;
}
