// Strict non-interpolated bottom-to-top physical surface layer stack (Bedrock -> Angular Talus -> Soil/Sand ->
// Tufted Vegetation -> Thick Snow Blanket / Glacial Blue Ice -> Concavity Wet Micro-Puddles) with crisp deposit
// edges, beveled rim normals, overhanging contact micro-shadows, and zero muddy RGB blending (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"

struct SurfacePhysicalLayerResult {
    float3 albedoRgb, perturbedNormalUnit;
    float4 resolvedOpticalChannels;
    float unresolvedNormalVariance, snowCrystalSparkle;
    float cavityAmbientOcclusion, directHeightMicroShadow, vegetationVelvetWeight;
};

struct SurfacePhysicalLayerAccumulator {
    float3 albedoRgb, normalTiltChart;
    float roughness, height, cavityAmbientOcclusion, toksvigVariance;
    float exposedRockFactor, vegetationWeight, snowIceCover, dominantLayerIndex;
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
    if (lithologyFamily == 3) return 3.0;
    return lithologyFamily == 5 ? 6.0 : 0.0;
}

float3 resolveSoilRegimeAlbedoAndRoughness(int soilRegime, out float soilRoughnessOut) {
    if (soilRegime == 2) { soilRoughnessOut = 0.87; return float3(0.270, 0.165, 0.100); }
    if (soilRegime == 3) { soilRoughnessOut = 0.85; return float3(0.300, 0.310, 0.320); }
    if (soilRegime == 4) { soilRoughnessOut = 0.88; return float3(0.540, 0.440, 0.300); }
    if (soilRegime == 5) { soilRoughnessOut = 0.72; return float3(0.110, 0.092, 0.072); }
    if (soilRegime == 6) { soilRoughnessOut = 0.78; return float3(0.135, 0.108, 0.092); }
    soilRoughnessOut = 0.90;
    return float3(0.088, 0.068, 0.048);
}

float3 resolveVegetationRegimeAlbedo(int vegetationRegime) {
    if (vegetationRegime == 1) return float3(0.135, 0.145, 0.092);
    if (vegetationRegime == 2) return float3(0.082, 0.148, 0.046);
    if (vegetationRegime == 3) return float3(0.210, 0.175, 0.082);
    return vegetationRegime == 4 ? float3(0.045, 0.092, 0.036) : float3(0.036, 0.068, 0.044);
}

void compositeLayerOntoStack(inout SurfacePhysicalLayerAccumulator state, float3 layerAlbedoRgb, float layerRoughness,
                             float3 layerNormalTiltChart, float layerHeight, float layerCavityOcclusion,
                             float layerToksvigVariance, float layerMask, float layerIndex, float2 layerCoordinateOffset) {
    state.albedoRgb = lerp(state.albedoRgb, layerAlbedoRgb, layerMask);
    state.roughness = lerp(state.roughness, layerRoughness, layerMask);
    state.normalTiltChart = lerp(state.normalTiltChart, layerNormalTiltChart, layerMask);
    state.height = lerp(state.height, layerHeight, layerMask);
    state.cavityAmbientOcclusion = lerp(state.cavityAmbientOcclusion, layerCavityOcclusion, layerMask);
    state.toksvigVariance = lerp(state.toksvigVariance, layerToksvigVariance, layerMask);
    if (layerMask > 0.5) { state.dominantLayerIndex = layerIndex; state.dominantCoordinateOffset = layerCoordinateOffset; }
}

SurfacePhysicalLayerResult evaluatePhysicalSurfaceLayerStack(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, PreparedSurfaceDetailFrame detailFrame,
    float3 mineralSubstrateAlbedoRgb, float4 surfaceOpticalChannels, float4 surfaceLayerCoverAndCurvature,
    float4 chunkLayerRegimesAndIce, SurfaceMicroReliefSample macroMicroRelief, float3 solidMacroNormalUnit,
    float3 radialUpUnit, float3 viewDirectionUnit, float horizontalFootprintMeters, float waterWeight,
    float3 positionDerivativeX, float3 positionDerivativeY, float4 soilAndSnowCoverDerivatives
) {
    const float rawUpwardCosine = dot(solidMacroNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05 ? 10.0 : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float macroCurvature = clamp(surfaceLayerCoverAndCurvature.w, -1.0, 1.0);
    const float wetness = saturate(surfaceOpticalChannels.y), exposedBedrockStrata = saturate(surfaceOpticalChannels.z);
    const float rawSnowCover = saturate(surfaceOpticalChannels.w);
    const float farFilterFactor = smoothstep(2.5, 18.0, horizontalFootprintMeters), closeDetailEnvelope = 1.0 - farFilterFactor;
    const int lithologyFamily = int(round(chunkLayerRegimesAndIce.x)), soilRegime = int(round(chunkLayerRegimesAndIce.y));
    const int vegetationRegime = int(round(chunkLayerRegimesAndIce.z));
    const float glacialBlueIceShare = saturate(chunkLayerRegimesAndIce.w - 1.0), bedrockLayerIndex = resolveBedrockDetailLayerIndex(lithologyFamily);

    // Precompute layer drives so buried underlying layers skip texture fetches and micro-POM runs ONCE per pixel.
    const float rawTalusCover = saturate(surfaceLayerCoverAndCurvature.z), rawSoilCover = saturate(surfaceLayerCoverAndCurvature.x);
    const float talusDrive = saturate(rawTalusCover + 0.25 * saturate(macroCurvature) * smoothstep(0.02, 0.18, rawTalusCover)) *
                             (1.0 - smoothstep(0.62, 0.88, slopeGradient));
    const float soilDrive = saturate(rawSoilCover + 0.30 * saturate(macroCurvature) * smoothstep(0.02, 0.16, rawSoilCover)) *
                            (1.0 - 0.65 * exposedBedrockStrata) * (1.0 - smoothstep(0.55, 0.85, slopeGradient));
    const float vegetationDrive = saturate(surfaceLayerCoverAndCurvature.y) * (1.0 - 0.75 * exposedBedrockStrata) *
                                  (1.0 - smoothstep(0.48, 0.72, slopeGradient));
    const float snowDrive = rawSnowCover > 0.005
        ? saturate(rawSnowCover - 0.55 * smoothstep(0.55, 1.15, slopeGradient) -
                   0.30 * saturate(-macroCurvature) * smoothstep(0.05, 0.25, rawSnowCover) +
                   0.28 * saturate(macroCurvature) * smoothstep(0.05, 0.25, rawSnowCover)) : 0.0;
    const bool solidSnowCoversGround = snowDrive > 0.96;
    const bool soilActive = !solidSnowCoversGround && (soilRegime > 0) && (soilDrive > 0.015);
    const bool vegetationActive = !solidSnowCoversGround && (vegetationRegime > 0) && (vegetationDrive > 0.015);
    const bool solidSoilCoversBedrock = soilActive && (soilDrive > 0.96), soilUsesAeolianSandLayer = soilActive && (soilRegime == 4);

    // Run depth-free 3-step micro-POM ONCE using the predicted top exposed layer (zero duplicate POM passes).
    float predictedPrimaryLayer = bedrockLayerIndex;
    float2 predictedPrimaryOffset = float2(0.0, 0.0);
    if (snowDrive >= 0.48) { predictedPrimaryLayer = 6.0; predictedPrimaryOffset = float2(0.61, 0.29); }
    else if (vegetationActive || (soilActive && !soilUsesAeolianSandLayer && soilDrive >= 0.48)) { predictedPrimaryLayer = 5.0; predictedPrimaryOffset = float2(0.37, 0.71); }
    else if (soilUsesAeolianSandLayer && soilDrive >= 0.48) { predictedPrimaryLayer = 6.0; predictedPrimaryOffset = float2(0.19, 0.53); }
    else if (talusDrive >= 0.48) { predictedPrimaryLayer = 4.0; predictedPrimaryOffset = float2(0.23, 0.41); }
    const float2 sharedParallaxCoordinate = evaluateSingleDominantMicroParallax(
        normalHeightCavityArray, detailFrame, predictedPrimaryLayer, predictedPrimaryOffset);

    SurfacePhysicalLayerAccumulator state = {
        max(mineralSubstrateAlbedoRgb, float3(0.015, 0.015, 0.015)), macroMicroRelief.macroBedrockNormalTiltChart,
        clamp(surfaceOpticalChannels.x, 0.25, 0.96), 0.5, 1.0, 0.0, 1.0, 0.0, 0.0, bedrockLayerIndex, float2(0.0, 0.0)
    };

    // Layer 0: Pure exposed fractured bedrock with lithology detail, strata/cleavage, and convex fracture edge wear.
    if (!solidSnowCoversGround && !solidSoilCoversBedrock) {
        const BakedSurfaceDetailSample bedrockDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, bedrockLayerIndex, float2(0.0, 0.0), sharedParallaxCoordinate);
        float3 bedrockAlbedo = state.albedoRgb * macroMicroRelief.albedoTintMultiplier * (1.0 + 0.70 * (bedrockDetail.albedoModulation - 0.5));
        const float bedrockEdgeWear = bedrockDetail.edgeWear * saturate(-macroCurvature * 1.5 + 0.35);
        bedrockAlbedo = lerp(bedrockAlbedo, lerp(bedrockAlbedo, max(bedrockAlbedo * 1.32, float3(0.18, 0.175, 0.17)), 0.35), bedrockEdgeWear * 0.65);
        state.albedoRgb = bedrockAlbedo; state.normalTiltChart += bedrockDetail.normalTiltChart * 1.15;
        state.roughness = clamp(surfaceOpticalChannels.x + 0.40 * (bedrockDetail.roughnessOffset - 0.5) - 0.08 * bedrockEdgeWear, 0.25, 0.96);
        state.height = bedrockDetail.height; state.cavityAmbientOcclusion = bedrockDetail.cavityAmbientOcclusion; state.toksvigVariance = bedrockDetail.toksvigVariance;
    }

    // Layer 1: Angular talus / scree / gravel clasts settling cleanly into bedrock pockets.
    if (!solidSnowCoversGround && !solidSoilCoversBedrock && talusDrive > 0.015) {
        const float2 talusOffset = float2(0.23, 0.41);
        const BakedSurfaceDetailSample talusDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 4.0, talusOffset, sharedParallaxCoordinate);
        const float talusEdgeSignal = talusDrive - (0.40 * state.height + 0.60 * (1.0 - talusDetail.height));
        const float talusHalfWidth = lerp(0.055, 0.38, farFilterFactor), talusMask = smoothstep(-talusHalfWidth, talusHalfWidth, talusEdgeSignal);
        state.cavityAmbientOcclusion *= (1.0 - 0.30 * smoothstep(-0.14, -0.02, talusEdgeSignal) * (1.0 - talusMask) * closeDetailEnvelope);
        float3 talusAlbedo = max(mineralSubstrateAlbedoRgb, float3(0.02, 0.02, 0.02)) * (0.94 * (1.0 + 0.70 * (talusDetail.albedoModulation - 0.5)));
        talusAlbedo = lerp(talusAlbedo, max(talusAlbedo * 1.25, float3(0.16, 0.155, 0.15)), talusDetail.edgeWear * 0.40);
        compositeLayerOntoStack(state, talusAlbedo, clamp(0.84 + 0.40 * (talusDetail.roughnessOffset - 0.5), 0.45, 0.96),
            talusDetail.normalTiltChart * 1.15, talusDetail.height, talusDetail.cavityAmbientOcclusion, talusDetail.toksvigVariance, talusMask, 4.0, talusOffset);
    }

    // Layers 2 & 3: Physical soil / loam / aeolian sand deposit + tufted grass / moss mat (scoped tightly for low register pressure).
    if (soilActive || vegetationActive) {
        const float soilLayerIndex = soilUsesAeolianSandLayer ? 6.0 : 5.0;
        const float2 soilOffset = soilUsesAeolianSandLayer ? float2(0.19, 0.53) : float2(0.37, 0.71);
        const BakedSurfaceDetailSample soilDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, soilLayerIndex, soilOffset, sharedParallaxCoordinate);
        if (soilActive) {
            float soilBaseRoughness = 0.90;
            const float3 soilPaletteRgb = resolveSoilRegimeAlbedoAndRoughness(soilRegime, soilBaseRoughness);
            const float soilReliefHeight = soilUsesAeolianSandLayer ? soilDetail.height : saturate(soilDetail.height * 2.5);
            const float soilEdgeFactor = soilDrive - (lerp(state.height, 0.50, farFilterFactor * 0.80) * 0.72 + (1.0 - soilReliefHeight) * 0.28);
            const float soilHalfWidth = lerp(0.045, 0.42, farFilterFactor), soilMask = smoothstep(-soilHalfWidth, soilHalfWidth, soilEdgeFactor);
            state.cavityAmbientOcclusion *= (1.0 - 0.35 * smoothstep(-0.14, -0.02, soilEdgeFactor) * (1.0 - soilMask) * closeDetailEnvelope);
            const float soilRimBand = smoothstep(-0.04, 0.06, soilEdgeFactor) * (1.0 - smoothstep(0.05, 0.16, soilEdgeFactor)) * closeDetailEnvelope;
            const float3 soilCoverGradientChart = resolveScreenSpaceChartGradient(soilAndSnowCoverDerivatives.xy, positionDerivativeX, positionDerivativeY, solidMacroNormalUnit, detailFrame);
            const float3 soilBevelTiltChart = -normalizeChartVectorOrZero(state.normalTiltChart * 0.72 + soilCoverGradientChart) * (0.34 * soilRimBand);
            const float3 soilAlbedo = soilPaletteRgb * ((1.0 + 0.10 * macroMicroRelief.broadWeatheringVariation) * (1.0 + 0.70 * (soilDetail.albedoModulation - 0.5)));
            compositeLayerOntoStack(state, soilAlbedo, clamp(soilBaseRoughness + 0.30 * (soilDetail.roughnessOffset - 0.5), 0.55, 0.96),
                soilDetail.normalTiltChart + soilBevelTiltChart, soilReliefHeight, soilDetail.cavityAmbientOcclusion, soilDetail.toksvigVariance, soilMask, soilLayerIndex, soilOffset);
            state.exposedRockFactor *= (1.0 - soilMask);
        }
        if (vegetationActive) {
            const float2 turfOffset = float2(0.37, 0.71);
            const BakedSurfaceDetailSample turfDetail = soilUsesAeolianSandLayer
                ? samplePreparedDetailLayer(normalHeightCavityArray, materialDetailArray, detailFrame, 5.0, turfOffset, sharedParallaxCoordinate) : soilDetail;
            const float3 foliageBaseRgb = resolveVegetationRegimeAlbedo(vegetationRegime);
            const float tuftThreshold = lerp(0.82, 0.26, vegetationDrive) + 0.28 * state.exposedRockFactor * state.height;
            const float vegetationEdgeFactor = lerp(turfDetail.height, 0.55, farFilterFactor * 0.75) - tuftThreshold;
            const float vegetationHalfWidth = lerp(0.038, 0.28, farFilterFactor), vegetationMask = smoothstep(-vegetationHalfWidth, vegetationHalfWidth, vegetationEdgeFactor);
            state.cavityAmbientOcclusion *= (1.0 - 0.32 * smoothstep(-0.12, -0.015, vegetationEdgeFactor) * (1.0 - vegetationMask) * closeDetailEnvelope);
            const float3 vegetationAlbedo = lerp(foliageBaseRgb * float3(0.62, 0.70, 0.64), foliageBaseRgb * float3(1.26, 1.18, 0.84),
                smoothstep(0.45, 0.92, turfDetail.height)) * (1.0 + 0.12 * macroMicroRelief.broadWeatheringVariation) *
                (1.0 + 0.55 * (turfDetail.albedoModulation - 0.5)) * (1.0 + 0.16 * turfDetail.edgeWear);
            compositeLayerOntoStack(state, vegetationAlbedo, clamp(0.91 + 0.16 * (turfDetail.roughnessOffset - 0.5), 0.84, 0.97),
                turfDetail.normalTiltChart * 0.72, turfDetail.height, turfDetail.cavityAmbientOcclusion, turfDetail.toksvigVariance, vegetationMask, 5.0, turfOffset);
            state.exposedRockFactor *= (1.0 - vegetationMask); state.vegetationWeight = vegetationMask;
        }
    }

    // Layer 4: Physical thick snow blanket & sheared glacial blue ice with razor-crisp edge, cushion rim, & shadow.
    float snowSparkle = macroMicroRelief.snowCrystalSparkle;
    if (snowDrive > 0.015) {
        const float2 snowOffset = float2(0.61, 0.29);
        const BakedSurfaceDetailSample snowDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 6.0, snowOffset, sharedParallaxCoordinate);
        const float snowEdgeSignal = snowDrive - lerp(state.height * 0.88 + 0.04, 0.50, farFilterFactor * 0.85) + (snowDetail.height - 0.5) * 0.14 * closeDetailEnvelope;
        const float snowHalfWidth = lerp(0.032, 0.48, farFilterFactor), snowMask = smoothstep(-snowHalfWidth, snowHalfWidth, snowEdgeSignal);
        state.cavityAmbientOcclusion *= (1.0 - 0.42 * smoothstep(-0.12, -0.01, snowEdgeSignal) * (1.0 - snowMask) * closeDetailEnvelope);
        const float snowCushionRim = smoothstep(-0.03, 0.10, snowEdgeSignal) * (1.0 - smoothstep(0.06, 0.22, snowEdgeSignal)) * closeDetailEnvelope;
        const float3 snowCoverGradientChart = resolveScreenSpaceChartGradient(soilAndSnowCoverDerivatives.zw, positionDerivativeX, positionDerivativeY, solidMacroNormalUnit, detailFrame);
        const float3 snowRimTiltChart = -normalizeChartVectorOrZero(state.normalTiltChart * 0.88 + snowCoverGradientChart) * (0.42 * snowCushionRim);
        const float blueIceMask = smoothstep(-0.04, 0.04, glacialBlueIceShare - (0.45 * snowDetail.height + 0.35 * saturate(snowEdgeSignal * 1.4))) * smoothstep(0.02, 0.08, glacialBlueIceShare);
        const float3 snowAlbedo = float3(0.82, 0.85, 0.90) * (1.0 + 0.24 * (snowDetail.albedoModulation - 0.5) + 0.08 * snowDetail.edgeWear);
        const float3 glacialIceAlbedo = float3(0.34, 0.55, 0.69) * (1.0 + 0.32 * (snowDetail.albedoModulation - 0.5));
        const float cryosphereRoughness = lerp(clamp(0.50 + 0.26 * (snowDetail.roughnessOffset - 0.5), 0.30, 0.72),
                                               clamp(0.28 + 0.14 * (snowDetail.roughnessOffset - 0.5), 0.16, 0.40), blueIceMask);
        compositeLayerOntoStack(state, lerp(snowAlbedo, glacialIceAlbedo, blueIceMask), cryosphereRoughness,
            snowDetail.normalTiltChart * 0.85 + snowRimTiltChart, snowDetail.height, snowDetail.cavityAmbientOcclusion,
            snowDetail.toksvigVariance, snowMask, 6.0, snowOffset);
        state.exposedRockFactor *= (1.0 - snowMask); state.vegetationWeight *= (1.0 - snowMask); state.snowIceCover = snowMask;
        snowSparkle = max(snowSparkle, snowDetail.edgeWear * 0.55 * (1.0 - blueIceMask) * closeDetailEnvelope);
    }

    // Single 2-tap height micro-shadow on the winning exposed surface layer (< 28 m) + concavity wet micro-puddles.
    const float directHeightMicroShadow = evaluateSingleDominantHeightMicroShadow(
        normalHeightCavityArray, detailFrame, state.dominantLayerIndex, state.dominantCoordinateOffset, sharedParallaxCoordinate, state.height);
    float effectiveFilmWetness = 0.0;
    const float dryGroundWetness = wetness * (1.0 - state.snowIceCover);
    if (dryGroundWetness > 0.12) {
        state.albedoRgb *= lerp(1.0, 0.56, smoothstep(0.12, 0.65, dryGroundWetness) * (1.0 - 0.45 * state.vegetationWeight));
        const float dampRaisedRoughness = lerp(state.roughness, clamp(0.46 + 0.10 * state.height, 0.46, 0.56), smoothstep(0.12, 0.70, dryGroundWetness));
        const float puddleMask = smoothstep(-0.025, 0.025, dryGroundWetness * 0.72 - state.height) *
                                 smoothstep(0.12, 0.25, dryGroundWetness) * (1.0 - smoothstep(0.18, 0.45, slopeGradient));
        state.roughness = lerp(dampRaisedRoughness, 0.10, puddleMask); state.normalTiltChart *= (1.0 - 0.92 * puddleMask);
        effectiveFilmWetness = lerp(dryGroundWetness * 0.35, 1.0, puddleMask);
    }

    const float3 worldTilt = state.normalTiltChart.x * detailFrame.eastTangentUnit + state.normalTiltChart.y * detailFrame.radialUpUnit + state.normalTiltChart.z * detailFrame.southTangentUnit;
    const float3 tangentTilt = worldTilt - solidMacroNormalUnit * dot(worldTilt, solidMacroNormalUnit);
    const float tangentTiltLength = length(tangentTilt);
    const float3 boundedTilt = tangentTiltLength > 1.0e-5 ? tangentTilt * (1.45 * rsqrt(1.45 * 1.45 + tangentTiltLength * tangentTiltLength)) : float3(0.0, 0.0, 0.0);
    float3 perturbedNormalUnit = normalize(solidMacroNormalUnit + boundedTilt);
    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.02) perturbedNormalUnit = normalize(perturbedNormalUnit + viewDirectionUnit * (0.02 - normalDotView));

    SurfacePhysicalLayerResult result = {
        min(lerp(state.albedoRgb, mineralSubstrateAlbedoRgb, waterWeight), float3(0.98, 0.98, 0.98)), perturbedNormalUnit,
        float4(state.roughness, effectiveFilmWetness, state.exposedRockFactor * exposedBedrockStrata, state.snowIceCover),
        macroMicroRelief.unresolvedNormalVariance + 0.35 * state.toksvigVariance, snowSparkle,
        clamp(state.cavityAmbientOcclusion, 0.15, 1.0), directHeightMicroShadow, state.vegetationWeight
    };
    return result;
}
