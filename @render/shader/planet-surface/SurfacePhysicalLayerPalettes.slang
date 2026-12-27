// Shared physical surface layer structs, screen-space gradient conversion, linear-sRGB mineral/soil/vegetation
// palettes, and bottom-to-top layer compositing helpers (Mikkelsen 2010; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"

struct SurfacePhysicalLayerResult {
    float3 albedoRgb;
    float3 perturbedNormalUnit;
    float4 resolvedOpticalChannels;
    float unresolvedNormalVariance;
    float snowCrystalSparkle;
    float cavityAmbientOcclusion;
    float directHeightMicroShadow;
    float vegetationVelvetWeight;
};

struct SurfacePhysicalLayerAccumulator {
    float3 albedoRgb;
    float3 normalTiltChart;
    float roughness;
    float height;
    float cavityAmbientOcclusion;
    float toksvigVariance;
    float exposedRockFactor;
    float vegetationWeight;
    float snowIceCover;
    float dominantLayerIndex;
    float2 dominantCoordinateOffset;
};

float3 normalizeChartVectorOrZero(float3 vectorValue) {
    const float lengthSquared = dot(vectorValue, vectorValue);
    return lengthSquared > 1.0e-8 ? (vectorValue * rsqrt(lengthSquared)) : float3(0.0, 0.0, 0.0);
}

// Converts precomputed uniform-flow screen-space scalar derivatives into a chart-space surface tangent gradient
// (Mikkelsen 2010) so beveled deposit rims require zero dynamic-branch ddx/ddy evaluations.
float3 resolveScreenSpaceChartGradient(float2 scalarDerivatives, float3 positionDerivativeX, float3 positionDerivativeY,
                                       float3 solidMacroNormalUnit, PreparedSurfaceDetailFrame frame) {
    const float3 crossY = cross(positionDerivativeY, solidMacroNormalUnit);
    const float3 crossX = cross(solidMacroNormalUnit, positionDerivativeX);
    const float determinant = dot(positionDerivativeX, crossY);
    if (abs(determinant) <= 1.0e-8) return float3(0.0, 0.0, 0.0);
    const float3 worldGradient = (crossY * scalarDerivatives.x + crossX * scalarDerivatives.y) / determinant;
    return float3(dot(worldGradient, frame.eastTangentUnit), dot(worldGradient, frame.radialUpUnit), dot(worldGradient, frame.southTangentUnit));
}

float resolveBedrockDetailLayerIndex(int lithologyFamily) {
    if (lithologyFamily == 1 || lithologyFamily == 4) return 1.0;
    if (lithologyFamily == 2) return 2.0;
    return lithologyFamily == 3 ? 3.0 : (lithologyFamily == 5 ? 6.0 : 0.0);
}

float3 resolveSoilRegimeAlbedoAndRoughness(int soilRegime, out float soilRoughnessOut) {
    static const float soilRoughnessTable[7] = {0.90, 0.90, 0.87, 0.85, 0.88, 0.72, 0.78};
    static const float3 soilAlbedoTable[7] = {
        float3(0.088, 0.068, 0.048), float3(0.088, 0.068, 0.048), float3(0.270, 0.165, 0.100),
        float3(0.300, 0.310, 0.320), float3(0.540, 0.440, 0.300), float3(0.110, 0.092, 0.072),
        float3(0.135, 0.108, 0.092),
    };
    const int tableIndex = (soilRegime >= 2 && soilRegime <= 6) ? soilRegime : 0;
    soilRoughnessOut = soilRoughnessTable[tableIndex];
    return soilAlbedoTable[tableIndex];
}

float3 resolveVegetationRegimeAlbedo(int vegetationRegime) {
    if (vegetationRegime == 1) return float3(0.112, 0.115, 0.076);
    if (vegetationRegime == 2) return lerp(float3(0.056, 0.084, 0.032), float3(0.105, 0.098, 0.046), 0.275);
    if (vegetationRegime == 3) return float3(0.158, 0.132, 0.068);
    return vegetationRegime == 4 ? float3(0.042, 0.064, 0.028) : float3(0.036, 0.052, 0.032);
}

void compositeLayerOntoStack(inout SurfacePhysicalLayerAccumulator state, float3 layerAlbedoRgb, float layerRoughness,
                             float3 layerNormalTiltChart, float layerHeight, float layerCavityOcclusion,
                             float layerToksvigVariance, float layerMask, float layerIndex,
                             float2 layerCoordinateOffset) {
    state.albedoRgb = lerp(state.albedoRgb, layerAlbedoRgb, layerMask);
    state.roughness = lerp(state.roughness, layerRoughness, layerMask);
    state.normalTiltChart = lerp(state.normalTiltChart, layerNormalTiltChart, layerMask);
    state.height = lerp(state.height, layerHeight, layerMask);
    state.cavityAmbientOcclusion = lerp(state.cavityAmbientOcclusion, layerCavityOcclusion, layerMask);
    state.toksvigVariance = lerp(state.toksvigVariance, layerToksvigVariance, layerMask);
    if (layerMask > 0.5) {
        state.dominantLayerIndex = layerIndex;
        state.dominantCoordinateOffset = layerCoordinateOffset;
    }
}

float evaluateLayerMaskWithContactOcclusion(float edgeSignal, float nearHalfWidth, float midHalfWidth,
                                            float farHalfWidth, float distanceFilterFactor, float farFilterFactor,
                                            float shadowStart, float shadowEnd, float occlusionStrength,
                                            float closeContactEnvelope, inout float cavityAmbientOcclusionInOut) {
    const float halfWidth = lerp(lerp(nearHalfWidth, midHalfWidth, distanceFilterFactor), farHalfWidth, farFilterFactor);
    const float layerMask = smoothstep(-halfWidth, halfWidth, edgeSignal);
    cavityAmbientOcclusionInOut *= 1.0 - occlusionStrength * smoothstep(shadowStart, shadowEnd, edgeSignal) * (1.0 - layerMask) * closeContactEnvelope;
    return layerMask;
}

float3 evaluateDepositBevelTiltChart(float rimBand, float baseNormalWeight, float rimStrength, float2 coverDerivatives,
                                     float3 baseNormalTiltChart, float3 positionDerivativeX, float3 positionDerivativeY,
                                     float3 solidMacroNormalUnit, PreparedSurfaceDetailFrame detailFrame) {
    if (rimBand <= 1.0e-3) return float3(0.0, 0.0, 0.0);
    const float3 coverGradient = resolveScreenSpaceChartGradient(
        coverDerivatives, positionDerivativeX, positionDerivativeY, solidMacroNormalUnit, detailFrame);
    return -normalizeChartVectorOrZero(baseNormalTiltChart * baseNormalWeight + coverGradient) * (rimStrength * rimBand);
}

float3 finalizePerturbedSurfaceNormalUnit(float3 normalTiltChart, PreparedSurfaceDetailFrame detailFrame,
                                          float3 solidMacroNormalUnit, float3 viewDirectionUnit) {
    const float3 worldTilt = normalTiltChart.x * detailFrame.eastTangentUnit +
        normalTiltChart.y * detailFrame.radialUpUnit + normalTiltChart.z * detailFrame.southTangentUnit;
    const float3 tangentTilt = worldTilt - solidMacroNormalUnit * dot(worldTilt, solidMacroNormalUnit);
    const float tiltLengthSquared = dot(tangentTilt, tangentTilt);
    const float3 boundedTilt = tiltLengthSquared > 1.0e-10
        ? (tangentTilt * (1.45 * rsqrt(1.45 * 1.45 + tiltLengthSquared))) : float3(0.0, 0.0, 0.0);
    const float3 perturbedNormalUnit = normalize(solidMacroNormalUnit + boundedTilt);
    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    return normalDotView < 0.02 ? normalize(perturbedNormalUnit + viewDirectionUnit * (0.02 - normalDotView)) : perturbedNormalUnit;
}
