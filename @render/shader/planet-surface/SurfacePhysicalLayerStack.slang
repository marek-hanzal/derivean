// Strict non-interpolated bottom-to-top physical surface layer stack (Bedrock -> Angular Talus -> Soil/Sand ->
// Tufted Vegetation -> Thick Snow Blanket / Glacial Blue Ice -> Concavity Wet Micro-Puddles) with multi-scale organic
// patch boundaries, near-field beveled rims & contact shadows, and earthy linear-sRGB palettes (docs/credits.md).
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"

struct SurfacePhysicalLayerResult {
    float3 albedoRgb, perturbedNormalUnit;
    float4 resolvedOpticalChannels;
    float unresolvedNormalVariance, snowCrystalSparkle, cavityAmbientOcclusion, directHeightMicroShadow, vegetationVelvetWeight;
};

struct SurfacePhysicalLayerAccumulator {
    float3 albedoRgb, normalTiltChart;
    float roughness, height, cavityAmbientOcclusion, toksvigVariance, exposedRockFactor, vegetationWeight, snowIceCover, dominantLayerIndex;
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
    const float3 crossY = cross(positionDerivativeY, solidMacroNormalUnit), crossX = cross(solidMacroNormalUnit, positionDerivativeX);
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
    if (soilRegime == 2) { soilRoughnessOut = 0.87; return float3(0.270, 0.165, 0.100); }
    if (soilRegime == 3) { soilRoughnessOut = 0.85; return float3(0.300, 0.310, 0.320); }
    if (soilRegime == 4) { soilRoughnessOut = 0.88; return float3(0.540, 0.440, 0.300); }
    if (soilRegime == 5) { soilRoughnessOut = 0.72; return float3(0.110, 0.092, 0.072); }
    if (soilRegime == 6) { soilRoughnessOut = 0.78; return float3(0.135, 0.108, 0.092); }
    soilRoughnessOut = 0.90; return float3(0.088, 0.068, 0.048);
}

float3 resolveVegetationRegimeAlbedo(int vegetationRegime, float macroPatchVariation) {
    if (vegetationRegime == 1) return float3(0.112, 0.115, 0.076);
    if (vegetationRegime == 2) return lerp(float3(0.056, 0.084, 0.032), float3(0.105, 0.098, 0.046), saturate(0.5 + 0.5 * macroPatchVariation) * 0.55);
    if (vegetationRegime == 3) return float3(0.158, 0.132, 0.068);
    return vegetationRegime == 4 ? float3(0.042, 0.064, 0.028) : float3(0.036, 0.052, 0.032);
}

float applyMacroPatchModulation(float baseDrive, float patchModulation) {
    return saturate(baseDrive + patchModulation * smoothstep(0.02, 0.20, baseDrive) * (1.0 - smoothstep(0.86, 0.99, baseDrive)));
}

void compositeLayerOntoStack(inout SurfacePhysicalLayerAccumulator state, float3 layerAlbedoRgb, float layerRoughness,
                             float3 layerNormalTiltChart, float layerHeight, float layerCavityOcclusion,
                             float layerToksvigVariance, float layerMask, float layerIndex, float2 layerCoordinateOffset) {
    state.albedoRgb = lerp(state.albedoRgb, layerAlbedoRgb, layerMask); state.roughness = lerp(state.roughness, layerRoughness, layerMask);
    state.normalTiltChart = lerp(state.normalTiltChart, layerNormalTiltChart, layerMask); state.height = lerp(state.height, layerHeight, layerMask);
    state.cavityAmbientOcclusion = lerp(state.cavityAmbientOcclusion, layerCavityOcclusion, layerMask); state.toksvigVariance = lerp(state.toksvigVariance, layerToksvigVariance, layerMask);
    if (layerMask > 0.5) { state.dominantLayerIndex = layerIndex; state.dominantCoordinateOffset = layerCoordinateOffset; }
}

SurfacePhysicalLayerResult evaluatePhysicalSurfaceLayerStack(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, PreparedSurfaceDetailFrame detailFrame,
    float3 mineralSubstrateAlbedoRgb, float4 surfaceOpticalChannels, float4 surfaceLayerCoverAndCurvature,
    float4 chunkLayerRegimesAndIce, float glacialBlueIceShareInput, SurfaceMicroReliefSample macroMicroRelief,
    float3 solidMacroNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float horizontalFootprintMeters,
    float waterWeight, float3 positionDerivativeX, float3 positionDerivativeY, float4 soilAndSnowCoverDerivatives
) {
    const float rawUpwardCosine = dot(solidMacroNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05 ? 10.0 : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float macroCurvature = clamp(surfaceLayerCoverAndCurvature.w, -1.0, 1.0);
    const float wetness = saturate(surfaceOpticalChannels.y), exposedBedrockStrata = saturate(surfaceOpticalChannels.z), rawSnowCover = saturate(surfaceOpticalChannels.w);
    const float farFilterFactor = smoothstep(2.5, 18.0, horizontalFootprintMeters), distanceFilterFactor = smoothstep(35.0, 260.0, detailFrame.eyeDistanceMeters);
    const float microBreakupFade = 1.0 - max(farFilterFactor, distanceFilterFactor) * 0.65, closeContactEnvelope = 1.0 - smoothstep(8.0, 24.0, detailFrame.eyeDistanceMeters);
    const float patchBreakupFade = 1.0 - smoothstep(260.0, 900.0, detailFrame.eyeDistanceMeters);
    const float macroVariation = detailFrame.macroPatchVariation * patchBreakupFade, mediumVariation = detailFrame.mediumPatchVariation * patchBreakupFade;
    const int lithologyFamily = int(round(chunkLayerRegimesAndIce.x)), soilRegime = int(round(chunkLayerRegimesAndIce.y)), vegetationRegime = int(round(chunkLayerRegimesAndIce.z));
    const float glacialBlueIceShare = saturate(glacialBlueIceShareInput), bedrockLayerIndex = resolveBedrockDetailLayerIndex(lithologyFamily);

    // Modulate cover drives with sweeping 5-60 m organic patches so layers skip buried fetches & POM runs ONCE.
    const float rawTalusCover = saturate(surfaceLayerCoverAndCurvature.z), rawSoilCover = saturate(surfaceLayerCoverAndCurvature.x);
    const float talusDrive = applyMacroPatchModulation(
        saturate(rawTalusCover + 0.25 * saturate(macroCurvature) * smoothstep(0.02, 0.18, rawTalusCover)) * (1.0 - smoothstep(0.62, 0.88, slopeGradient)),
        (macroVariation * 0.55 - mediumVariation * 0.45) * 0.24);
    const float soilDrive = applyMacroPatchModulation(
        saturate(rawSoilCover + 0.30 * saturate(macroCurvature) * smoothstep(0.02, 0.16, rawSoilCover)) * (1.0 - 0.65 * exposedBedrockStrata) * (1.0 - smoothstep(0.55, 0.85, slopeGradient)),
        (macroVariation * 0.65 + mediumVariation * 0.35) * 0.26);
    const float vegetationDrive = applyMacroPatchModulation(
        saturate(surfaceLayerCoverAndCurvature.y) * (1.0 - 0.75 * exposedBedrockStrata) * (1.0 - smoothstep(0.48, 0.72, slopeGradient)),
        (macroVariation * 0.60 + mediumVariation * 0.40) * 0.26);
    const float snowDrive = rawSnowCover > 0.005 ? applyMacroPatchModulation(
        saturate(rawSnowCover - 0.55 * smoothstep(0.55, 1.15, slopeGradient) - 0.30 * saturate(-macroCurvature) * smoothstep(0.05, 0.25, rawSnowCover) +
                 0.28 * saturate(macroCurvature) * smoothstep(0.05, 0.25, rawSnowCover)), (-macroVariation * 0.55 + mediumVariation * 0.45) * 0.26) : 0.0;
    const bool solidSnowCoversGround = snowDrive > 0.96, soilActive = !solidSnowCoversGround && (soilRegime > 0) && (soilDrive > 0.015);
    const bool vegetationActive = !solidSnowCoversGround && (vegetationRegime > 0) && (vegetationDrive > 0.015);
    const bool solidSoilCoversBedrock = soilActive && (soilDrive > 0.96), soilUsesAeolianSandLayer = soilActive && (soilRegime == 4);

    // Run depth-free 3-step micro-POM ONCE using the predicted top exposed layer (zero duplicate POM passes).
    float predictedPrimaryLayer = bedrockLayerIndex; float2 predictedPrimaryOffset = float2(0.0, 0.0);
    if (snowDrive >= 0.48) { predictedPrimaryLayer = 6.0; predictedPrimaryOffset = float2(0.61, 0.29); }
    else if (vegetationActive || (soilActive && !soilUsesAeolianSandLayer && soilDrive >= 0.48)) { predictedPrimaryLayer = 5.0; predictedPrimaryOffset = float2(0.37, 0.71); }
    else if (soilUsesAeolianSandLayer && soilDrive >= 0.48) { predictedPrimaryLayer = 6.0; predictedPrimaryOffset = float2(0.19, 0.53); }
    else if (talusDrive >= 0.48) { predictedPrimaryLayer = 4.0; predictedPrimaryOffset = float2(0.23, 0.41); }
    const float2 sharedParallaxCoordinate = evaluateSingleDominantMicroParallax(normalHeightCavityArray, detailFrame, predictedPrimaryLayer, predictedPrimaryOffset);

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
        const float talusEdgeSignal = (talusDrive - 0.50) + ((talusDetail.height - 0.50) * 0.60 - (state.height - 0.50) * 0.40) * 0.28 * microBreakupFade;
        const float talusHalfWidth = lerp(lerp(0.036, 0.095, distanceFilterFactor), 0.14, farFilterFactor), talusMask = smoothstep(-talusHalfWidth, talusHalfWidth, talusEdgeSignal);
        state.cavityAmbientOcclusion *= (1.0 - 0.22 * smoothstep(-0.14, -0.02, talusEdgeSignal) * (1.0 - talusMask) * closeContactEnvelope);
        float3 talusAlbedo = max(mineralSubstrateAlbedoRgb, float3(0.02, 0.02, 0.02)) * (0.94 * (1.0 + 0.70 * (talusDetail.albedoModulation - 0.5)));
        talusAlbedo = lerp(talusAlbedo, max(talusAlbedo * 1.25, float3(0.16, 0.155, 0.15)), talusDetail.edgeWear * 0.40);
        compositeLayerOntoStack(state, talusAlbedo, clamp(0.84 + 0.40 * (talusDetail.roughnessOffset - 0.5), 0.45, 0.96),
            talusDetail.normalTiltChart * 1.15, talusDetail.height, talusDetail.cavityAmbientOcclusion, talusDetail.toksvigVariance, talusMask, 4.0, talusOffset);
    }

    // Layers 2 & 3: Physical soil / loam / aeolian sand deposit + natural tufted grass / moss carpets.
    if (soilActive || vegetationActive) {
        const float soilLayerIndex = soilUsesAeolianSandLayer ? 6.0 : 5.0;
        const float2 soilOffset = soilUsesAeolianSandLayer ? float2(0.19, 0.53) : float2(0.37, 0.71);
        const BakedSurfaceDetailSample soilDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, soilLayerIndex, soilOffset, sharedParallaxCoordinate);
        if (soilActive) {
            float soilBaseRoughness = 0.90;
            float3 soilPaletteRgb = resolveSoilRegimeAlbedoAndRoughness(soilRegime, soilBaseRoughness);
            if (soilRegime == 1) {
                const float humicVegetationPresence = vegetationRegime > 0 ? vegetationDrive : 0.0;
                soilPaletteRgb = lerp(max(mineralSubstrateAlbedoRgb, float3(0.03, 0.03, 0.03)) * 0.72, soilPaletteRgb,
                    smoothstep(0.08, 0.55, humicVegetationPresence));
            }
            const float soilReliefHeight = soilUsesAeolianSandLayer ? soilDetail.height : saturate(soilDetail.height * 2.5);
            const float soilEdgeFactor = (soilDrive - 0.50) + ((soilReliefHeight - 0.50) * 0.35 - (state.height - 0.50) * 0.65) * 0.28 * microBreakupFade;
            const float soilHalfWidth = lerp(lerp(0.032, 0.090, distanceFilterFactor), 0.14, farFilterFactor), soilMask = smoothstep(-soilHalfWidth, soilHalfWidth, soilEdgeFactor);
            state.cavityAmbientOcclusion *= (1.0 - 0.26 * smoothstep(-0.14, -0.02, soilEdgeFactor) * (1.0 - soilMask) * closeContactEnvelope);
            const float soilRimBand = smoothstep(-0.04, 0.06, soilEdgeFactor) * (1.0 - smoothstep(0.05, 0.16, soilEdgeFactor)) * closeContactEnvelope;
            const float3 soilBevelTiltChart = soilRimBand > 1.0e-3
                ? (-normalizeChartVectorOrZero(state.normalTiltChart * 0.72 + resolveScreenSpaceChartGradient(soilAndSnowCoverDerivatives.xy, positionDerivativeX, positionDerivativeY, solidMacroNormalUnit, detailFrame)) * (0.34 * soilRimBand)) : float3(0.0, 0.0, 0.0);
            const float3 soilAlbedo = soilPaletteRgb * ((1.0 + 0.10 * macroMicroRelief.broadWeatheringVariation) * (1.0 + 0.70 * (soilDetail.albedoModulation - 0.5)));
            compositeLayerOntoStack(state, soilAlbedo, clamp(soilBaseRoughness + 0.30 * (soilDetail.roughnessOffset - 0.5), 0.55, 0.96),
                soilDetail.normalTiltChart + soilBevelTiltChart, soilReliefHeight, soilDetail.cavityAmbientOcclusion, soilDetail.toksvigVariance, soilMask, soilLayerIndex, soilOffset);
            state.exposedRockFactor *= (1.0 - soilMask);
        }
        if (vegetationActive) {
            const float2 turfOffset = float2(0.37, 0.71);
            const BakedSurfaceDetailSample turfDetail = soilUsesAeolianSandLayer
                ? samplePreparedDetailLayer(normalHeightCavityArray, materialDetailArray, detailFrame, 5.0, turfOffset, sharedParallaxCoordinate) : soilDetail;
            const float3 foliageBaseRgb = resolveVegetationRegimeAlbedo(vegetationRegime, macroVariation);
            const float tuftThreshold = 0.46 - (0.08 * mediumVariation + 0.06 * macroVariation) * smoothstep(0.02, 0.16, vegetationDrive) + 0.08 * state.exposedRockFactor;
            const float vegetationEdgeFactor = vegetationDrive - tuftThreshold + ((turfDetail.height - 0.50) * 0.65 - state.exposedRockFactor * (state.height - 0.50) * 0.35) * 0.28 * microBreakupFade;
            const float vegetationHalfWidth = lerp(lerp(0.030, 0.085, distanceFilterFactor), 0.13, farFilterFactor), vegetationMask = smoothstep(-vegetationHalfWidth, vegetationHalfWidth, vegetationEdgeFactor);
            state.cavityAmbientOcclusion *= (1.0 - 0.22 * smoothstep(-0.12, -0.015, vegetationEdgeFactor) * (1.0 - vegetationMask) * closeContactEnvelope);
            const float3 vegetationAlbedo = lerp(foliageBaseRgb * float3(0.76, 0.74, 0.65), foliageBaseRgb * float3(1.16, 1.12, 0.88),
                smoothstep(0.42, 0.92, turfDetail.height)) * (1.0 + 0.12 * macroMicroRelief.broadWeatheringVariation) *
                (1.0 + 0.45 * (turfDetail.albedoModulation - 0.5)) * (1.0 + 0.12 * turfDetail.edgeWear);
            compositeLayerOntoStack(state, vegetationAlbedo, clamp(0.91 + 0.16 * (turfDetail.roughnessOffset - 0.5), 0.84, 0.97),
                turfDetail.normalTiltChart * 0.72, turfDetail.height, turfDetail.cavityAmbientOcclusion, turfDetail.toksvigVariance, vegetationMask, 5.0, turfOffset);
            state.exposedRockFactor *= (1.0 - vegetationMask); state.vegetationWeight = vegetationMask;
        }
    }

    // Layer 4: Physical thick snow blanket & sheared glacial blue ice with near-field cushion rim & contact shadow.
    float snowSparkle = macroMicroRelief.snowCrystalSparkle;
    if (snowDrive > 0.015) {
        const float2 snowOffset = float2(0.61, 0.29);
        const BakedSurfaceDetailSample snowDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 6.0, snowOffset, sharedParallaxCoordinate);
        const float snowEdgeSignal = (snowDrive - 0.50) + ((snowDetail.height - 0.50) * 0.45 - (state.height - 0.50) * 0.55) * 0.28 * microBreakupFade;
        const float snowHalfWidth = lerp(lerp(0.026, 0.075, distanceFilterFactor), 0.13, farFilterFactor), snowMask = smoothstep(-snowHalfWidth, snowHalfWidth, snowEdgeSignal);
        state.cavityAmbientOcclusion *= (1.0 - 0.30 * smoothstep(-0.12, -0.01, snowEdgeSignal) * (1.0 - snowMask) * closeContactEnvelope);
        const float snowCushionRim = smoothstep(-0.03, 0.10, snowEdgeSignal) * (1.0 - smoothstep(0.06, 0.22, snowEdgeSignal)) * closeContactEnvelope;
        const float3 snowRimTiltChart = snowCushionRim > 1.0e-3
            ? (-normalizeChartVectorOrZero(state.normalTiltChart * 0.88 + resolveScreenSpaceChartGradient(soilAndSnowCoverDerivatives.zw, positionDerivativeX, positionDerivativeY, solidMacroNormalUnit, detailFrame)) * (0.42 * snowCushionRim)) : float3(0.0, 0.0, 0.0);
        const float blueIceMask = smoothstep(-0.04, 0.04, glacialBlueIceShare - (0.45 * snowDetail.height + 0.35 * saturate(snowEdgeSignal * 1.4))) * smoothstep(0.02, 0.08, glacialBlueIceShare);
        const float3 snowAlbedo = float3(0.82, 0.85, 0.90) * (1.0 + 0.24 * (snowDetail.albedoModulation - 0.5) + 0.08 * snowDetail.edgeWear);
        const float3 glacialIceAlbedo = float3(0.34, 0.55, 0.69) * (1.0 + 0.32 * (snowDetail.albedoModulation - 0.5));
        const float cryosphereRoughness = lerp(clamp(0.50 + 0.26 * (snowDetail.roughnessOffset - 0.5), 0.30, 0.72), clamp(0.28 + 0.14 * (snowDetail.roughnessOffset - 0.5), 0.16, 0.40), blueIceMask);
        compositeLayerOntoStack(state, lerp(snowAlbedo, glacialIceAlbedo, blueIceMask), cryosphereRoughness,
            snowDetail.normalTiltChart * 0.85 + snowRimTiltChart, snowDetail.height, snowDetail.cavityAmbientOcclusion, snowDetail.toksvigVariance, snowMask, 6.0, snowOffset);
        state.exposedRockFactor *= (1.0 - snowMask); state.vegetationWeight *= (1.0 - snowMask); state.snowIceCover = snowMask;
        snowSparkle = max(snowSparkle, snowDetail.edgeWear * 0.55 * (1.0 - blueIceMask) * closeContactEnvelope);
    }

    // Single 2-tap height micro-shadow on the winning exposed surface layer (< 28 m) + concavity wet micro-puddles.
    const float directHeightMicroShadow = evaluateSingleDominantHeightMicroShadow(
        normalHeightCavityArray, detailFrame, state.dominantLayerIndex, state.dominantCoordinateOffset, sharedParallaxCoordinate, state.height);
    float effectiveFilmWetness = 0.0;
    const float dryGroundWetness = wetness * (1.0 - state.snowIceCover);
    if (dryGroundWetness > 0.12) {
        state.albedoRgb *= lerp(1.0, 0.56, smoothstep(0.12, 0.65, dryGroundWetness) * (1.0 - 0.45 * state.vegetationWeight));
        const float dampRoughnessBlend = smoothstep(0.12, 0.70, dryGroundWetness);
        const float dampMineralRoughness = lerp(state.roughness, clamp(0.46 + 0.10 * state.height, 0.46, 0.56), dampRoughnessBlend);
        const float dampVegetationRoughness = lerp(state.roughness, max(state.roughness * 0.85, 0.74), dampRoughnessBlend);
        const float dampRaisedRoughness = lerp(dampMineralRoughness, dampVegetationRoughness, state.vegetationWeight);
        const float puddleMask = smoothstep(-0.025, 0.025, dryGroundWetness * 0.68 - state.height) *
            smoothstep(0.36, 0.56, dryGroundWetness) * (1.0 - smoothstep(0.16, 0.40, slopeGradient)) * (1.0 - 0.95 * state.vegetationWeight);
        state.roughness = lerp(dampRaisedRoughness, 0.10, puddleMask); state.normalTiltChart *= (1.0 - 0.92 * puddleMask);
        effectiveFilmWetness = lerp(smoothstep(0.12, 0.30, dryGroundWetness) * dryGroundWetness * 0.35, 1.0, puddleMask) *
            (1.0 - 0.85 * state.vegetationWeight);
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
