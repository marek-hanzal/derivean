// Physical vitreous basaltic glass / convective lava fragment shader over authoritative magma-ocean crust plates.
// Combines isotropic fractured volcanic rock + scoria clasts (Layers 0 & 4) with micro-POM, jagged 3D slab lips,
// hairline thermal-contraction cooling cracks, fibrous convective slag/upwelling veins inside molten pools, and
// close-range directional fissure rim specular (Hon et al. 1994; Solomatov 2000; Pollack, Toon & Khare 1973; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceMagmaCrustField.slang"
#include "planet-surface/SurfaceNoisePrimitives.slang"

struct MagmaCrustShadingResult {
    float3 reflectedRadianceRgb;
    float resolvedTemperatureKelvin;
    float blendWeight;
};

float3 evaluateMagmaSurfaceChartDeltaWorld(MagmaCrustShaderUniforms magmaUniforms, float2 chartPositionMeters,
                                           float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld) {
    const float planetRadiusMeters = max(magmaUniforms.anchorSurfaceChartAndRadius.w, 10000.0);
    const float2 scaledChart = chartPositionMeters / planetRadiusMeters;
    const float squaredOffset = dot(scaledChart, scaledChart);
    const float lengthFactor = sqrt(1.0 + squaredOffset);
    const float inverseLengthFactor = 1.0 / lengthFactor;
    const float3 fragmentSurfaceChart = float3(
        chartPositionMeters.x * inverseLengthFactor,
        -planetRadiusMeters * squaredOffset * inverseLengthFactor / (1.0 + lengthFactor),
        chartPositionMeters.y * inverseLengthFactor);
    const float3 deltaSurfaceChart = fragmentSurfaceChart - magmaUniforms.anchorSurfaceChartAndRadius.xyz;
    return deltaSurfaceChart.x * chartEastWorld + deltaSurfaceChart.y * chartUpWorld +
           deltaSurfaceChart.z * chartSouthWorld;
}

// Multi-scale stretched convective lava crusting & upwelling modulation inside exposed liquid magma rifts/pools.
float evaluateConvectiveMagmaSurfaceDeltaKelvin(float2 chartMeters, float elapsedSeconds, float detailFade,
                                                float liquidExposureWeight, float basaltHeightSignal) {
    if (liquidExposureWeight <= 1.0e-3 || detailFade <= 1.0e-3) {
        return 0.0;
    }
    const float drift = elapsedSeconds * 0.026;
    const float2 coordinate = chartMeters * 0.42 + float2(drift, -drift * 0.62);
    const float2 domainWarp = float2(
        sin(coordinate.y * 1.45 + coordinate.x * 0.55 + drift) * 0.85 + cos(coordinate.x * 2.9 - coordinate.y * 1.8) * 0.35,
        cos(coordinate.x * 1.55 - coordinate.y * 0.65 - drift * 0.8) * 0.85 + sin(coordinate.y * 3.1 + coordinate.x * 1.7) * 0.35);
    const float2 advected = coordinate + domainWarp;
    const float broadSlag = sin(advected.x * 1.85 + cos(advected.y * 1.65) * 1.4);
    const float ropyFolds = cos(advected.y * 4.4 + sin(advected.x * 3.6 + drift * 0.5) * 1.6);
    const float narrowUpwellingSeam = pow(saturate(1.0 - abs(sin(advected.x * 2.4 - advected.y * 1.9))), 4.0);
    const float cooledSlagShreds = smoothstep(0.05, 0.78, 0.55 * broadSlag + 0.45 * ropyFolds + (basaltHeightSignal - 0.5) * 0.55);
    // Darker cooling skin bands (-460 K, fiery orange -> deep crimson) offset by narrow incandescent upwelling seams (+110 K).
    const float deltaKelvin = narrowUpwellingSeam * 110.0 - cooledSlagShreds * 460.0 + (0.5 - basaltHeightSignal) * 75.0;
    return deltaKelvin * liquidExposureWeight * detailFade;
}

MagmaCrustShadingResult evaluateMagmaCrustSurfaceShading(
    MagmaCrustShaderUniforms magmaUniforms, Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray,
    float4 emissionAndMagmaInput, float2 chartPositionMeters, float3 voxelCoordinates, uint2 originCells,
    uint cellsPerMeterUnsigned, float3 materialDerivativeX, float3 materialDerivativeY, float3 solidMacroNormal,
    float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit, float3 directSolarIrradianceOverPi,
    float3 moonDirectionUnit, float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance,
    SurfaceFlashlightLightSample flashlightSample, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float horizontalFootprintMeters, float eyeDistanceMeters, float roofOcclusion
) {
    MagmaCrustShadingResult output = {float3(0.0, 0.0, 0.0), emissionAndMagmaInput.w, 0.0};
    if (magmaUniforms.stateParameters.x <= 0.5 || eyeDistanceMeters >= 1600.0) {
        return output;
    }
    const float rawCrustWeight = saturate(emissionAndMagmaInput.x);
    const float bulkTemperatureKelvin = emissionAndMagmaInput.y;
    const float fullCoverageFlag = emissionAndMagmaInput.z;
    const float vertexTemperatureKelvin = emissionAndMagmaInput.w;
    const float solidusKelvin = magmaUniforms.stateParameters.z;
    if (rawCrustWeight <= 1.0e-3 || bulkTemperatureKelvin <= solidusKelvin) {
        return output;
    }
    const float shorelineGate = fullCoverageFlag > 0.5
        ? 1.0
        : (rawCrustWeight * smoothstep(solidusKelvin * 0.36, solidusKelvin * 0.43, vertexTemperatureKelvin));
    const float bolideRelease =
        1.0 - smoothstep(bulkTemperatureKelvin + 120.0, bulkTemperatureKelvin + 260.0, vertexTemperatureKelvin);
    const float distanceBlend = 1.0 - smoothstep(1050.0, 1550.0, eyeDistanceMeters);
    const float activeWeight = shorelineGate * bolideRelease * distanceBlend;
    if (activeWeight <= 1.0e-3) {
        return output;
    }

    // Sample isotropic fractured igneous rock (Layer 0) + rough volcanic scoria (Layer 4) BEFORE Voronoi edge evaluation
    // so centimeter-scale broken rock height drives natural jagged basalt fracture rims along every glowing fissure.
    const PreparedSurfaceDetailFrame detailFrame = prepareSurfaceDetailFrame(
        voxelCoordinates, originCells, cellsPerMeterUnsigned, materialDerivativeX, materialDerivativeY,
        solidMacroNormal, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters);
    const float2 parallaxCoordinate =
        evaluateSingleDominantMicroParallax(normalHeightCavityArray, detailFrame, 0.0, float2(0.0, 0.0));
    BakedSurfaceDetailSample basaltDetail = samplePreparedDetailLayer(
        normalHeightCavityArray, materialDetailArray, detailFrame, 0.0, float2(0.0, 0.0), parallaxCoordinate);
    if (detailFrame.fineStochasticFade > 0.02) {
        const BakedSurfaceDetailSample scoriaDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 4.0, float2(0.31, 0.67), parallaxCoordinate);
        const float scoriaPatchWeight =
            saturate(0.32 + 0.30 * detailFrame.mediumPatchVariation) * detailFrame.fineStochasticFade;
        blendPreparedDetailSampleChannels(basaltDetail, scoriaDetail, scoriaPatchWeight, 1.08);
    }

    const float3 deltaWorldMeters = evaluateMagmaSurfaceChartDeltaWorld(
        magmaUniforms, chartPositionMeters, chartEastWorld, chartUpWorld, chartSouthWorld);

    const float minorFootprint = min(length(materialDerivativeX), length(materialDerivativeY));
    const float visibilityFootprint = clamp(sqrt(max(minorFootprint * horizontalFootprintMeters, 1.0e-6)), 0.01, 64.0);
    const float edgeRockBreakupNormalized = (basaltDetail.height - 0.5) * 2.0;
    const GpuMagmaCrustFieldSample field = evaluateGpuMagmaCrustField(
        magmaUniforms, deltaWorldMeters, chartEastWorld, chartUpWorld, chartSouthWorld, materialDerivativeX,
        materialDerivativeY, bulkTemperatureKelvin, visibilityFootprint, eyeDistanceMeters, edgeRockBreakupNormalized);

    const float3 rawWallChart = float3(dot(field.dominantFissureWallDirectionWorldUnit, chartEastWorld),
                                       dot(field.dominantFissureWallDirectionWorldUnit, chartUpWorld),
                                       dot(field.dominantFissureWallDirectionWorldUnit, chartSouthWorld));
    const float3 wallTangentRaw = rawWallChart - radialUpUnit * dot(rawWallChart, radialUpUnit);
    const float wallTangentLength = length(wallTangentRaw);
    const float3 wallTangentUnit = wallTangentLength > 1.0e-4
        ? (wallTangentRaw / wallTangentLength)
        : normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float clearDistanceMeters = max(field.dominantEdgeDistanceMeters - field.dominantRiftHalfWidthMeters, 0.0);
    const float liquidExposure = max(field.combinedRiftFactor, field.combinedFounderingFraction);
    const float baseSolidCrustMask = 1.0 - smoothstep(0.16, 0.68, liquidExposure);
    const float closeDetailEnvelope = 1.0 - smoothstep(0.08, 1.45, visibilityFootprint);

    float pixelTemperatureKelvin = field.surfaceTemperatureKelvin;
    const float convectiveDeltaKelvin = evaluateConvectiveMagmaSurfaceDeltaKelvin(
        chartPositionMeters, magmaUniforms.stateParameters.y, closeDetailEnvelope,
        smoothstep(0.14, 0.68, liquidExposure), basaltDetail.height);
    pixelTemperatureKelvin = max(field.crustFloorKelvin, pixelTemperatureKelvin + convectiveDeltaKelvin);

    // Cooled dark slag rafts floating inside foundering magma pools recover rocky volcanic relief & glassy sheen.
    const float cooledSlagRaftMask =
        smoothstep(1640.0, 1300.0, pixelTemperatureKelvin) * (1.0 - field.meltoutFraction) * closeDetailEnvelope;
    const float solidCrustMask = max(baseSolidCrustMask, cooledSlagRaftMask * 0.88);

    float hairlineLipWeight = 0.0;
    if (baseSolidCrustMask > 0.35 && eyeDistanceMeters < 58.0 && visibilityFootprint < 0.28) {
        const float hairlineFade =
            (1.0 - smoothstep(0.04, 0.24, visibilityFootprint)) * (1.0 - smoothstep(26.0, 56.0, eyeDistanceMeters));
        float cellStress = 0.0;
        const float hairlineMask =
            evaluateThermalContractionHairlineCrack(chartPositionMeters, 2.25, visibilityFootprint, cellStress);
        const float riftHeatProximity = exp(-clearDistanceMeters * 0.42);
        const float thermalStress =
            saturate((1.0 - field.combinedSlabAgeUnit) * 0.55 + riftHeatProximity * 0.70) *
            smoothstep(0.24, 0.80, cellStress + 0.25 * detailFrame.macroPatchVariation);
        const float hairlineEmberKelvin = lerp(1160.0, 1580.0, saturate(hairlineMask * thermalStress));
        const float hairlineBlend =
            hairlineMask * baseSolidCrustMask * hairlineFade * smoothstep(0.08, 0.38, thermalStress);
        pixelTemperatureKelvin =
            max(pixelTemperatureKelvin, lerp(pixelTemperatureKelvin, hairlineEmberKelvin, hairlineBlend));
        hairlineLipWeight = hairlineMask * baseSolidCrustMask * hairlineFade;
    }

    const float lipSteepBand = exp(-clearDistanceMeters * clearDistanceMeters / (0.16 * 0.16)) *
                               smoothstep(0.0, 0.05, clearDistanceMeters + 0.03);
    const float rimOuterRoll =
        smoothstep(0.20, 0.55, clearDistanceMeters) * (1.0 - smoothstep(0.70, 1.75, clearDistanceMeters));
    const float3 rimNormalPerturbation =
        wallTangentUnit * ((1.20 * lipSteepBand - 0.30 * rimOuterRoll) * baseSolidCrustMask * field.detailVisibility);
    const float3 detailWorldTilt =
        (basaltDetail.normalTiltChart.x * detailFrame.eastTangentUnit +
         basaltDetail.normalTiltChart.y * detailFrame.radialUpUnit +
         basaltDetail.normalTiltChart.z * detailFrame.southTangentUnit) * (1.42 * solidCrustMask);
    const float3 combinedTilt = detailWorldTilt + rimNormalPerturbation;
    const float3 tangentTilt = combinedTilt - solidMacroNormal * dot(combinedTilt, solidMacroNormal);
    const float tiltLength = length(tangentTilt);
    const float3 boundedTilt =
        tiltLength > 1.0e-5 ? tangentTilt * (1.60 * rsqrt(1.60 * 1.60 + tiltLength * tiltLength)) : float3(0.0, 0.0, 0.0);
    float3 shadingNormal = normalize(solidMacroNormal + boundedTilt);
    const float normalDotView = dot(shadingNormal, viewDirectionUnit);
    if (normalDotView < 0.03) shadingNormal = normalize(shadingNormal + viewDirectionUnit * (0.03 - normalDotView));

    // Cool obsidian-charcoal chilled volcanic basalt (Pollack, Toon & Khare 1973; n ~ 1.53 -> F0 = 0.044).
    const float3 chilledBasaltAlbedo =
        float3(0.038, 0.041, 0.046) * (1.0 + 0.80 * (basaltDetail.albedoModulation - 0.5)) +
        float3(0.028, 0.030, 0.033) * basaltDetail.edgeWear * solidCrustMask;
    const float3 resolvedAlbedo = lerp(float3(0.054, 0.044, 0.040), chilledBasaltAlbedo, solidCrustMask);
    const float glassyBasaltRoughness =
        clamp(0.42 + 0.44 * (basaltDetail.roughnessOffset - 0.5) - 0.16 * basaltDetail.edgeWear, 0.22, 0.88);
    const float resolvedRoughness = lerp(0.58, glassyBasaltRoughness, solidCrustMask);
    const float cavityOcclusion =
        lerp(1.0, clamp(basaltDetail.cavityAmbientOcclusion * (1.0 - 0.30 * hairlineLipWeight), 0.18, 1.0), solidCrustMask);
    const float4 magmaOpticalChannels = float4(resolvedRoughness, 0.0, solidCrustMask, 0.0);

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedo, shadingNormal, solidMacroNormal, viewDirectionUnit, magmaOpticalChannels,
        0.35 * basaltDetail.toksvigVariance * solidCrustMask, 0.0, diffuseSkyAndBounceIrradiance, sunDirectionUnit,
        directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample,
        cavityOcclusion, saturate(cavityOcclusion * (1.0 - 0.65 * roofOcclusion)), 1.0, true, 0.0);

    if (solidCrustMask > 0.02 && clearDistanceMeters < 7.0) {
        const float3 fissureRadiance = resolveSurfaceEmissionRadiance(field.incandescentRiftKelvin, float4(0.0, 0.0, 0.0, 0.0));
        const float effectiveWidth = max(2.0 * field.dominantRiftHalfWidthMeters, 0.35);
        const float solidAngleFactor =
            (effectiveWidth / sqrt((clearDistanceMeters + 0.26) * (clearDistanceMeters + 0.26) + effectiveWidth * effectiveWidth)) *
            (1.0 - smoothstep(2.4, 6.8, clearDistanceMeters)) * field.detailVisibility * solidCrustMask;
        const float3 fissureLightDirection = normalize(wallTangentUnit + 0.22 * radialUpUnit);
        const float basaltGlassNormalReflectance = 0.044;
        const float microfacetAlpha = clamp(resolvedRoughness * resolvedRoughness, 0.045, 0.88);
        const float specularCoherence = 1.0 - smoothstep(0.22, 0.78, resolvedRoughness);
        float3 fissureDiffuse = float3(0.0, 0.0, 0.0), fissureSpecular = float3(0.0, 0.0, 0.0);
        accumulateDielectricSolidDirectLight(
            shadingNormal, solidMacroNormal, viewDirectionUnit, fissureLightDirection,
            fissureRadiance * (0.36 * solidAngleFactor), microfacetAlpha, 0.06, basaltGlassNormalReflectance,
            specularCoherence, cavityOcclusion, 1.0, 1.05, fissureDiffuse, fissureSpecular);
        const float rimGrazing = pow(1.0 - saturate(dot(shadingNormal, viewDirectionUnit)), 3.2);
        const float rimFacing = saturate(dot(shadingNormal, wallTangentUnit) * 0.72 + 0.28);
        reflectedRadiance += resolvedAlbedo * fissureDiffuse + fissureSpecular * 0.92 +
            fissureRadiance * (basaltGlassNormalReflectance * 0.68 * rimGrazing * rimFacing * solidAngleFactor * (1.0 - resolvedRoughness));
    }

    output.reflectedRadianceRgb = reflectedRadiance;
    output.resolvedTemperatureKelvin = lerp(vertexTemperatureKelvin, pixelTemperatureKelvin, activeWeight);
    output.blendWeight = activeWeight;
    return output;
}
