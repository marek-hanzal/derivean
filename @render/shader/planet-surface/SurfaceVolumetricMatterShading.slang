// Clean primitive material/mixture shading for 3D volumetric terrain: preserves authoritative CPU mineralogy albedo,
// physical roughness, smooth wetness response, and crisp geometric normals lit directly by Sun, cascade shadows,
// baked 3D volumetric occlusion + GTAO, clipmap GI/sky bounce, and atmospheric sky with zero baked detail noise.
#pragma once

#include "planet-surface/VolumetricTerrainCommon.slang"

struct VolumetricMatterShadingResult {
    float3 albedoRgb;
    float3 perturbedNormalUnit;
    float4 resolvedOpticalChannels;
    float unresolvedNormalVariance;
    float snowCrystalSparkle;
    float cavityAmbientOcclusion;
    float directHeightMicroShadow;
    float vegetationVelvetWeight;
};

VolumetricMatterShadingResult evaluateVolumetricMatterShading(
    VolumetricTerrainVertexOutput input, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit
) {
    const float bedrockWeight = saturate(input.primarySurfaceWeights.x);
    const float vegetationTurfWeight = saturate(input.primarySurfaceWeights.w);
    const float snowFirnWeight = saturate(input.cryosphereAndSandWeights.x);
    const float glacialBlueIceWeight = saturate(input.cryosphereAndSandWeights.y);
    const float snowIceCover = saturate(snowFirnWeight + glacialBlueIceWeight);

    float3 shadedAlbedo = clamp(input.linearAlbedoAndBakedOcclusion.xyz, float3(0.0015), float3(0.96));
    float resolvedRoughness = clamp(input.opticalStrataAndTemperature.x, 0.14, 0.97);

    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float wetness = saturate(input.opticalStrataAndTemperature.y);
    const float dryGroundWetness = wetness * (1.0 - snowIceCover);
    float effectiveFilmWetness = 0.0;
    if (dryGroundWetness > 0.12) {
        const float dampBlend = smoothstep(0.12, 0.70, dryGroundWetness);
        shadedAlbedo *= lerp(1.0, 0.56, smoothstep(0.12, 0.65, dryGroundWetness) * (1.0 - 0.45 * vegetationTurfWeight));
        const float dampMineralRoughness = lerp(resolvedRoughness, 0.48, dampBlend);
        const float dampTurfRoughness = lerp(resolvedRoughness, max(resolvedRoughness * 0.85, 0.74), dampBlend);
        const float dampRoughness = lerp(dampMineralRoughness, dampTurfRoughness, vegetationTurfWeight);
        const float poolingFilm = smoothstep(0.45, 0.85, dryGroundWetness) *
            (1.0 - smoothstep(0.16, 0.40, slopeGradient)) * (1.0 - 0.95 * vegetationTurfWeight);
        resolvedRoughness = lerp(dampRoughness, 0.14, poolingFilm);
        effectiveFilmWetness = lerp(smoothstep(0.12, 0.30, dryGroundWetness) * dryGroundWetness * 0.35, 1.0,
                                    poolingFilm) * (1.0 - 0.85 * vegetationTurfWeight);
    }

    float3 geometricNormalUnit = surfaceNormalUnit;
    const float normalDotView = dot(geometricNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.02) {
        geometricNormalUnit = normalize(geometricNormalUnit + viewDirectionUnit * (0.02 - normalDotView));
    }

    VolumetricMatterShadingResult result;
    result.albedoRgb = min(shadedAlbedo, float3(0.98, 0.98, 0.98));
    result.perturbedNormalUnit = geometricNormalUnit;
    result.resolvedOpticalChannels = float4(resolvedRoughness, effectiveFilmWetness, bedrockWeight, snowIceCover);
    result.unresolvedNormalVariance = 0.0;
    result.snowCrystalSparkle = 0.0;
    result.cavityAmbientOcclusion = 1.0;
    result.directHeightMicroShadow = 1.0;
    result.vegetationVelvetWeight = vegetationTurfWeight;
    return result;
}
