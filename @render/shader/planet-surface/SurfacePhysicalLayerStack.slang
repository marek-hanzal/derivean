// Strict observer-independent bottom-to-top physical surface layer stack (Bedrock -> Angular Talus -> Soil/Sand ->
// Tufted Vegetation -> Thick Snow Blanket / Glacial Blue Ice -> Concavity Wet Micro-Puddles) driven strictly by
// authoritative CPU cover fractions plus sub-meter baked detail relief, beveled rims, cavity AO, and micro-POM.
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceMaterialGrain.slang"
#include "planet-surface/SurfacePhysicalLayerPalettes.slang"

SurfacePhysicalLayerResult evaluatePhysicalSurfaceLayerStack(
    Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray, PreparedSurfaceDetailFrame detailFrame,
    float3 mineralSubstrateAlbedoRgb, float4 surfaceOpticalChannels, float4 surfaceLayerCoverAndCurvature,
    float4 chunkLayerRegimesAndIce, float glacialBlueIceShareInput, SurfaceMicroReliefSample macroMicroRelief,
    float3 solidMacroNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit, float horizontalFootprintMeters,
    float waterWeight, float3 positionDerivativeX, float3 positionDerivativeY, float4 soilAndSnowCoverDerivatives
) {
    const float rawUpwardCosine = dot(solidMacroNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0 : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float macroCurvature = clamp(surfaceLayerCoverAndCurvature.w, -1.0, 1.0);
    const float wetness = saturate(surfaceOpticalChannels.y);
    const float exposedBedrockStrata = saturate(surfaceOpticalChannels.z);
    const float rawSnowCover = saturate(surfaceOpticalChannels.w);
    const float farFilterFactor = smoothstep(2.5, 18.0, horizontalFootprintMeters);
    const float distanceFilterFactor = smoothstep(35.0, 260.0, detailFrame.eyeDistanceMeters);
    const float microBreakupFade = 1.0 - max(farFilterFactor, distanceFilterFactor) * 0.65;
    const float closeContactEnvelope = 1.0 - smoothstep(8.0, 24.0, detailFrame.eyeDistanceMeters);
    const int lithologyFamily = int(round(chunkLayerRegimesAndIce.x));
    const int soilRegime = int(round(chunkLayerRegimesAndIce.y));
    const int vegetationRegime = int(round(chunkLayerRegimesAndIce.z));
    const float glacialBlueIceShare = saturate(glacialBlueIceShareInput);
    const float bedrockLayerIndex = resolveBedrockDetailLayerIndex(lithologyFamily);

    // Derive cover drives strictly from authoritative CPU state + physical slope retention (zero cover-invention noise).
    const float talusDrive = saturate(saturate(surfaceLayerCoverAndCurvature.z) * (1.0 - smoothstep(0.62, 0.88, slopeGradient)));
    const float soilDrive = saturate(saturate(surfaceLayerCoverAndCurvature.x) * (1.0 - 0.65 * exposedBedrockStrata) *
                                     (1.0 - smoothstep(0.55, 0.85, slopeGradient)));
    const float vegetationDrive = saturate(saturate(surfaceLayerCoverAndCurvature.y) *
                                           (1.0 - 0.75 * exposedBedrockStrata) *
                                           (1.0 - smoothstep(0.48, 0.72, slopeGradient)));
    const float snowDrive = rawSnowCover > 0.005 ? saturate(rawSnowCover - 0.55 * smoothstep(0.55, 1.15, slopeGradient)) : 0.0;
    const bool solidSnowCoversGround = snowDrive > 0.96;
    const bool soilActive = !solidSnowCoversGround && (soilRegime > 0) && (soilDrive > 0.015);
    const bool vegetationActive = !solidSnowCoversGround && (vegetationRegime > 0) && (vegetationDrive > 0.015);
    const bool solidSoilCoversBedrock = soilActive && (soilDrive > 0.96);
    const bool soilUsesAeolianSandLayer = soilActive && (soilRegime == 4);

    // Run depth-free 3-step micro-POM ONCE using the predicted top exposed layer (zero duplicate POM passes).
    float3 dominantLayerAndOffset = float3(bedrockLayerIndex, 0.0, 0.0);
    if (snowDrive >= 0.48) {
        dominantLayerAndOffset = float3(6.0, 0.61, 0.29);
    } else if (vegetationActive || (soilActive && !soilUsesAeolianSandLayer && soilDrive >= 0.48)) {
        dominantLayerAndOffset = float3(5.0, 0.37, 0.71);
    } else if (soilUsesAeolianSandLayer && soilDrive >= 0.48) {
        dominantLayerAndOffset = float3(6.0, 0.19, 0.53);
    } else if (talusDrive >= 0.48) {
        dominantLayerAndOffset = float3(4.0, 0.23, 0.41);
    }
    const float2 sharedParallaxCoordinate = evaluateSingleDominantMicroParallax(
        normalHeightCavityArray, detailFrame, dominantLayerAndOffset.x, dominantLayerAndOffset.yz);

    SurfacePhysicalLayerAccumulator state = {
        max(mineralSubstrateAlbedoRgb, float3(0.0015, 0.0015, 0.0015)), macroMicroRelief.macroBedrockNormalTiltChart,
        clamp(surfaceOpticalChannels.x, 0.25, 0.96), 0.5, 1.0, 0.0, 1.0, 0.0, 0.0, bedrockLayerIndex, float2(0.0, 0.0)
    };

    // Layer 0: Pure exposed fractured bedrock with lithology detail, strata/cleavage, and convex fracture edge wear.
    if (!solidSnowCoversGround && !solidSoilCoversBedrock) {
        const BakedSurfaceDetailSample bedrockDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, bedrockLayerIndex, float2(0.0, 0.0),
            sharedParallaxCoordinate);
        const float3 bedrockAlbedo = state.albedoRgb * macroMicroRelief.albedoTintMultiplier *
                                     (1.0 + 0.70 * (bedrockDetail.albedoModulation - 0.5));
        const float bedrockEdgeWear = bedrockDetail.edgeWear * saturate(-macroCurvature * 1.5 + 0.35);
        const float dryBedrockEdgeFloorWeight = smoothstep(
            0.028, 0.050, max(mineralSubstrateAlbedoRgb.r, max(mineralSubstrateAlbedoRgb.g, mineralSubstrateAlbedoRgb.b)));
        const float3 wornBedrockRgb = lerp(
            bedrockAlbedo, max(bedrockAlbedo * 1.32, float3(0.18, 0.175, 0.17) * dryBedrockEdgeFloorWeight), 0.35);
        state.albedoRgb = lerp(bedrockAlbedo, wornBedrockRgb, bedrockEdgeWear * 0.65);
        state.normalTiltChart += bedrockDetail.normalTiltChart * 1.15;
        state.roughness = clamp(
            surfaceOpticalChannels.x + 0.40 * (bedrockDetail.roughnessOffset - 0.5) - 0.08 * bedrockEdgeWear, 0.25, 0.96);
        state.height = bedrockDetail.height;
        state.cavityAmbientOcclusion = bedrockDetail.cavityAmbientOcclusion;
        state.toksvigVariance = bedrockDetail.toksvigVariance;
    }

    // Layer 1: Angular talus / scree / gravel clasts settling cleanly into bedrock pockets.
    if (!solidSnowCoversGround && !solidSoilCoversBedrock && talusDrive > 0.015) {
        const float2 talusOffset = float2(0.23, 0.41);
        const BakedSurfaceDetailSample talusDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 4.0, talusOffset, sharedParallaxCoordinate);
        const float talusEdgeSignal = (talusDrive - 0.50) +
            ((talusDetail.height - 0.50) * 0.60 - (state.height - 0.50) * 0.40) * 0.28 * microBreakupFade;
        const float talusMask = evaluateLayerMaskWithContactOcclusion(
            talusEdgeSignal, 0.036, 0.095, 0.14, distanceFilterFactor, farFilterFactor, -0.14, -0.02, 0.22,
            closeContactEnvelope, state.cavityAmbientOcclusion);
        float3 talusAlbedo = max(mineralSubstrateAlbedoRgb, float3(0.02, 0.02, 0.02)) *
                             (0.94 * (1.0 + 0.70 * (talusDetail.albedoModulation - 0.5)));
        talusAlbedo = lerp(talusAlbedo, max(talusAlbedo * 1.25, float3(0.16, 0.155, 0.15)), talusDetail.edgeWear * 0.40);
        compositeLayerOntoStack(state, talusAlbedo, clamp(0.84 + 0.40 * (talusDetail.roughnessOffset - 0.5), 0.45, 0.96),
            talusDetail.normalTiltChart * 1.15, talusDetail.height, talusDetail.cavityAmbientOcclusion,
            talusDetail.toksvigVariance, talusMask, 4.0, talusOffset);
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
                soilPaletteRgb = lerp(max(mineralSubstrateAlbedoRgb, float3(0.03, 0.03, 0.03)) * 0.72, soilPaletteRgb,
                                      smoothstep(0.08, 0.55, vegetationRegime > 0 ? vegetationDrive : 0.0));
            }
            const float soilReliefHeight = soilUsesAeolianSandLayer ? soilDetail.height : saturate(soilDetail.height * 2.5);
            const float soilEdgeFactor = (soilDrive - 0.50) +
                ((soilReliefHeight - 0.50) * 0.35 - (state.height - 0.50) * 0.65) * 0.28 * microBreakupFade;
            const float soilMask = evaluateLayerMaskWithContactOcclusion(
                soilEdgeFactor, 0.032, 0.090, 0.14, distanceFilterFactor, farFilterFactor, -0.14, -0.02, 0.26,
                closeContactEnvelope, state.cavityAmbientOcclusion);
            const float soilRimBand =
                smoothstep(-0.04, 0.06, soilEdgeFactor) * (1.0 - smoothstep(0.05, 0.16, soilEdgeFactor)) * closeContactEnvelope;
            const float3 soilBevelTiltChart = evaluateDepositBevelTiltChart(
                soilRimBand, 0.72, 0.34, soilAndSnowCoverDerivatives.xy, state.normalTiltChart, positionDerivativeX,
                positionDerivativeY, solidMacroNormalUnit, detailFrame);
            const float3 soilAlbedo = soilPaletteRgb * (1.0 + 0.70 * (soilDetail.albedoModulation - 0.5));
            compositeLayerOntoStack(state, soilAlbedo, clamp(soilBaseRoughness + 0.30 * (soilDetail.roughnessOffset - 0.5), 0.55, 0.96),
                soilDetail.normalTiltChart + soilBevelTiltChart, soilReliefHeight, soilDetail.cavityAmbientOcclusion,
                soilDetail.toksvigVariance, soilMask, soilLayerIndex, soilOffset);
            state.exposedRockFactor *= (1.0 - soilMask);
        }
        if (vegetationActive) {
            const float2 turfOffset = float2(0.37, 0.71);
            const BakedSurfaceDetailSample turfDetail = soilUsesAeolianSandLayer
                ? samplePreparedDetailLayer(normalHeightCavityArray, materialDetailArray, detailFrame, 5.0, turfOffset,
                                            sharedParallaxCoordinate) : soilDetail;
            const float3 foliageBaseRgb = resolveVegetationRegimeAlbedo(vegetationRegime);
            const float tuftThreshold = 0.46 + 0.08 * state.exposedRockFactor;
            const float vegetationEdgeFactor = vegetationDrive - tuftThreshold +
                ((turfDetail.height - 0.50) * 0.65 - state.exposedRockFactor * (state.height - 0.50) * 0.35) *
                0.28 * microBreakupFade;
            const float vegetationMask = evaluateLayerMaskWithContactOcclusion(
                vegetationEdgeFactor, 0.030, 0.085, 0.13, distanceFilterFactor, farFilterFactor, -0.12, -0.015, 0.22,
                closeContactEnvelope, state.cavityAmbientOcclusion);
            const float3 vegetationAlbedo =
                lerp(foliageBaseRgb * float3(0.76, 0.74, 0.65), foliageBaseRgb * float3(1.16, 1.12, 0.88),
                     smoothstep(0.42, 0.92, turfDetail.height)) *
                (1.0 + 0.45 * (turfDetail.albedoModulation - 0.5)) * (1.0 + 0.12 * turfDetail.edgeWear);
            compositeLayerOntoStack(state, vegetationAlbedo, clamp(0.91 + 0.16 * (turfDetail.roughnessOffset - 0.5), 0.84, 0.97),
                turfDetail.normalTiltChart * 0.72, turfDetail.height, turfDetail.cavityAmbientOcclusion,
                turfDetail.toksvigVariance, vegetationMask, 5.0, turfOffset);
            state.exposedRockFactor *= (1.0 - vegetationMask);
            state.vegetationWeight = vegetationMask;
        }
    }

    // Layer 4: Physical thick snow blanket & sheared glacial blue ice with near-field cushion rim & contact shadow.
    float snowSparkle = macroMicroRelief.snowCrystalSparkle;
    if (snowDrive > 0.015) {
        const float2 snowOffset = float2(0.61, 0.29);
        const BakedSurfaceDetailSample snowDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 6.0, snowOffset, sharedParallaxCoordinate);
        const float snowEdgeSignal = (snowDrive - 0.50) +
            ((snowDetail.height - 0.50) * 0.45 - (state.height - 0.50) * 0.55) * 0.28 * microBreakupFade;
        const float snowMask = evaluateLayerMaskWithContactOcclusion(
            snowEdgeSignal, 0.026, 0.075, 0.13, distanceFilterFactor, farFilterFactor, -0.12, -0.01, 0.30,
            closeContactEnvelope, state.cavityAmbientOcclusion);
        const float snowCushionRim =
            smoothstep(-0.03, 0.10, snowEdgeSignal) * (1.0 - smoothstep(0.06, 0.22, snowEdgeSignal)) * closeContactEnvelope;
        const float3 snowRimTiltChart = evaluateDepositBevelTiltChart(
            snowCushionRim, 0.88, 0.42, soilAndSnowCoverDerivatives.zw, state.normalTiltChart, positionDerivativeX,
            positionDerivativeY, solidMacroNormalUnit, detailFrame);
        const float blueIceMask =
            smoothstep(-0.04, 0.04, glacialBlueIceShare - (0.45 * snowDetail.height + 0.35 * saturate(snowEdgeSignal * 1.4))) *
            smoothstep(0.02, 0.08, glacialBlueIceShare);
        const float3 snowAlbedo = float3(0.82, 0.85, 0.90) * (1.0 + 0.24 * (snowDetail.albedoModulation - 0.5) + 0.08 * snowDetail.edgeWear);
        const float3 glacialIceAlbedo = float3(0.34, 0.55, 0.69) * (1.0 + 0.32 * (snowDetail.albedoModulation - 0.5));
        const float cryosphereRoughness = lerp(clamp(0.50 + 0.26 * (snowDetail.roughnessOffset - 0.5), 0.30, 0.72),
            clamp(0.28 + 0.14 * (snowDetail.roughnessOffset - 0.5), 0.16, 0.40), blueIceMask);
        compositeLayerOntoStack(state, lerp(snowAlbedo, glacialIceAlbedo, blueIceMask), cryosphereRoughness,
            snowDetail.normalTiltChart * 0.85 + snowRimTiltChart, snowDetail.height, snowDetail.cavityAmbientOcclusion,
            snowDetail.toksvigVariance, snowMask, 6.0, snowOffset);
        state.exposedRockFactor *= (1.0 - snowMask);
        state.vegetationWeight *= (1.0 - snowMask);
        state.snowIceCover = snowMask;
        snowSparkle = max(snowSparkle, snowDetail.edgeWear * 0.55 * (1.0 - blueIceMask) * closeContactEnvelope);
    }

    // Single 2-tap height micro-shadow on the winning exposed surface layer (< 28 m) + concavity wet micro-puddles.
    const float directHeightMicroShadow = evaluateSingleDominantHeightMicroShadow(
        normalHeightCavityArray, detailFrame, state.dominantLayerIndex, state.dominantCoordinateOffset,
        sharedParallaxCoordinate, state.height);
    float effectiveFilmWetness = 0.0;
    const float dryGroundWetness = wetness * (1.0 - state.snowIceCover);
    if (dryGroundWetness > 0.12) {
        state.albedoRgb *= lerp(1.0, 0.56, smoothstep(0.12, 0.65, dryGroundWetness) * (1.0 - 0.45 * state.vegetationWeight));
        const float dampRoughnessBlend = smoothstep(0.12, 0.70, dryGroundWetness);
        const float dampMineralRoughness = lerp(state.roughness, clamp(0.46 + 0.10 * state.height, 0.46, 0.56), dampRoughnessBlend);
        const float dampVegetationRoughness = lerp(state.roughness, max(state.roughness * 0.85, 0.74), dampRoughnessBlend);
        const float puddleMask = smoothstep(-0.025, 0.025, dryGroundWetness * 0.68 - state.height) *
            smoothstep(0.36, 0.56, dryGroundWetness) * (1.0 - smoothstep(0.16, 0.40, slopeGradient)) *
            (1.0 - 0.95 * state.vegetationWeight);
        state.roughness = lerp(lerp(dampMineralRoughness, dampVegetationRoughness, state.vegetationWeight), 0.10, puddleMask);
        state.normalTiltChart *= (1.0 - 0.92 * puddleMask);
        effectiveFilmWetness = lerp(smoothstep(0.12, 0.30, dryGroundWetness) * dryGroundWetness * 0.35, 1.0, puddleMask) *
            (1.0 - 0.85 * state.vegetationWeight);
    }
    const float3 perturbedNormalUnit = finalizePerturbedSurfaceNormalUnit(state.normalTiltChart, detailFrame, solidMacroNormalUnit, viewDirectionUnit);
    SurfacePhysicalLayerResult result = {
        min(lerp(state.albedoRgb, mineralSubstrateAlbedoRgb, waterWeight), float3(0.98, 0.98, 0.98)), perturbedNormalUnit,
        float4(state.roughness, effectiveFilmWetness, state.exposedRockFactor * exposedBedrockStrata, state.snowIceCover),
        macroMicroRelief.unresolvedNormalVariance + 0.35 * state.toksvigVariance, snowSparkle,
        clamp(state.cavityAmbientOcclusion, 0.15, 1.0), directHeightMicroShadow, state.vegetationWeight
    };
    return result;
}
