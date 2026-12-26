// Physical dielectric melt-crust optical fragment shading driven strictly by authoritative CPU/GPU melt-crust
// thermal state and vertex matteAlbedo (zero shader-invented temperatures). Combines isotropic fractured rock and
// vesicular crust micro-relief (Layers 0 & 4) with micro-POM, stepped fissure-rim normal bevels, and directional
// incandescent fissure-rim specular reflection (Hon et al. 1994; Solomatov 2000; Pollack, Toon & Khare 1973; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceMagmaCrustField.slang"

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

MagmaCrustShadingResult evaluateMagmaCrustSurfaceShading(
    MagmaCrustShaderUniforms magmaUniforms, Sampler2DArray normalHeightCavityArray, Sampler2DArray materialDetailArray,
    float4 thermalAndCrustInput, float3 baseSurfaceAlbedo, float2 chartPositionMeters, float3 voxelCoordinates,
    uint2 originCells, uint cellsPerMeterUnsigned, float3 materialDerivativeX, float3 materialDerivativeY,
    float3 solidMacroNormal, float3 radialUpUnit, float3 viewDirectionUnit, float3 sunDirectionUnit,
    float3 directSolarIrradianceOverPi, float3 moonDirectionUnit, float3 directMoonIrradianceOverPi,
    float3 diffuseSkyAndBounceIrradiance, SurfaceFlashlightLightSample flashlightSample, float3 chartEastWorld,
    float3 chartUpWorld, float3 chartSouthWorld, float horizontalFootprintMeters, float eyeDistanceMeters,
    float roofOcclusion, float screenSpaceAmbientOcclusion
) {
    MagmaCrustShadingResult output = {float3(0.0, 0.0, 0.0), thermalAndCrustInput.w, 0.0};
    if (magmaUniforms.stateParameters.x <= 0.5 || eyeDistanceMeters >= 1600.0) {
        return output;
    }
    // thermalAndCrustInput.x carries the authoritative per-vertex molten-plate flag (0.0 on dry shorelines, quenched
    // collars, live bolide craters, and live seismic edits; 1.0 strictly on unedited molten plates).
    const float authoritativePlateWeight = saturate(thermalAndCrustInput.x);
    const float bulkTemperatureKelvin = thermalAndCrustInput.y;
    const float vertexTemperatureKelvin = thermalAndCrustInput.w;
    const float solidusKelvin = magmaUniforms.stateParameters.z;
    if (authoritativePlateWeight <= 1.0e-3 || bulkTemperatureKelvin <= solidusKelvin) {
        return output;
    }
    const float distanceBlend = 1.0 - smoothstep(1050.0, 1550.0, eyeDistanceMeters);
    const float activeWeight = authoritativePlateWeight * distanceBlend;
    if (activeWeight <= 1.0e-3) {
        return output;
    }

    const PreparedSurfaceDetailFrame detailFrame = prepareSurfaceDetailFrame(
        voxelCoordinates, originCells, cellsPerMeterUnsigned, materialDerivativeX, materialDerivativeY,
        solidMacroNormal, radialUpUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters);
    const float2 parallaxCoordinate =
        evaluateSingleDominantMicroParallax(normalHeightCavityArray, detailFrame, 0.0, float2(0.0, 0.0));
    BakedSurfaceDetailSample fracturedRockDetail = samplePreparedDetailLayer(
        normalHeightCavityArray, materialDetailArray, detailFrame, 0.0, float2(0.0, 0.0), parallaxCoordinate);
    if (detailFrame.fineStochasticFade > 0.02) {
        const BakedSurfaceDetailSample vesicularCrustDetail = samplePreparedDetailLayer(
            normalHeightCavityArray, materialDetailArray, detailFrame, 4.0, float2(0.31, 0.67), parallaxCoordinate);
        const float vesicularPatchWeight =
            saturate(0.32 + 0.30 * detailFrame.mediumPatchVariation) * detailFrame.fineStochasticFade;
        blendPreparedDetailSampleChannels(fracturedRockDetail, vesicularCrustDetail, vesicularPatchWeight, 1.08);
    }

    const float3 deltaWorldMeters = evaluateMagmaSurfaceChartDeltaWorld(
        magmaUniforms, chartPositionMeters, chartEastWorld, chartUpWorld, chartSouthWorld);
    const float minorFootprint = min(length(materialDerivativeX), length(materialDerivativeY));
    const float visibilityFootprint = clamp(sqrt(max(minorFootprint * horizontalFootprintMeters, 1.0e-6)), 0.01, 64.0);
    const GpuMagmaCrustFieldSample field = evaluateGpuMagmaCrustField(
        magmaUniforms, deltaWorldMeters, chartEastWorld, chartUpWorld, chartSouthWorld, materialDerivativeX,
        materialDerivativeY, bulkTemperatureKelvin, visibilityFootprint, eyeDistanceMeters);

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
    const float solidCrustMask = (1.0 - smoothstep(0.16, 0.68, liquidExposure)) * (1.0 - field.meltoutFraction);
    const float pixelTemperatureKelvin =
        clamp(field.surfaceTemperatureKelvin, field.crustFloorKelvin, bulkTemperatureKelvin);

    const float lipSteepBand = exp(-clearDistanceMeters * clearDistanceMeters / (0.16 * 0.16)) *
                               smoothstep(0.0, 0.05, clearDistanceMeters + 0.03);
    const float rimOuterRoll =
        smoothstep(0.20, 0.55, clearDistanceMeters) * (1.0 - smoothstep(0.70, 1.75, clearDistanceMeters));
    const float3 rimNormalPerturbation =
        wallTangentUnit * ((1.20 * lipSteepBand - 0.30 * rimOuterRoll) * solidCrustMask * field.detailVisibility);
    const float3 detailWorldTilt =
        (fracturedRockDetail.normalTiltChart.x * detailFrame.eastTangentUnit +
         fracturedRockDetail.normalTiltChart.y * detailFrame.radialUpUnit +
         fracturedRockDetail.normalTiltChart.z * detailFrame.southTangentUnit) * (1.42 * solidCrustMask);
    const float3 combinedTilt = detailWorldTilt + rimNormalPerturbation;
    const float3 tangentTilt = combinedTilt - solidMacroNormal * dot(combinedTilt, solidMacroNormal);
    const float tiltLength = length(tangentTilt);
    const float3 boundedTilt =
        tiltLength > 1.0e-5 ? tangentTilt * (1.60 * rsqrt(1.60 * 1.60 + tiltLength * tiltLength)) : float3(0.0, 0.0, 0.0);
    float3 shadingNormal = normalize(solidMacroNormal + boundedTilt);
    const float normalDotView = dot(shadingNormal, viewDirectionUnit);
    if (normalDotView < 0.03) shadingNormal = normalize(shadingNormal + viewDirectionUnit * (0.03 - normalDotView));

    // Preserve authoritative CPU vertex matteAlbedo while applying strictly zero-mean optical micro-relief contrast.
    const float3 safeBaseAlbedo = max(baseSurfaceAlbedo, float3(0.004, 0.004, 0.004));
    const float3 chilledCrustAlbedo =
        safeBaseAlbedo * (1.0 + 0.80 * (fracturedRockDetail.albedoModulation - 0.5)) +
        safeBaseAlbedo * (0.65 * fracturedRockDetail.edgeWear * solidCrustMask);
    const float3 resolvedAlbedo = lerp(safeBaseAlbedo, chilledCrustAlbedo, solidCrustMask);
    const float vitreousCrustRoughness = clamp(
        0.42 + 0.44 * (fracturedRockDetail.roughnessOffset - 0.5) - 0.16 * fracturedRockDetail.edgeWear, 0.22, 0.88);
    const float resolvedRoughness = lerp(0.58, vitreousCrustRoughness, solidCrustMask);
    const float cavityOcclusion =
        lerp(1.0, clamp(fracturedRockDetail.cavityAmbientOcclusion, 0.18, 1.0), solidCrustMask);
    const float4 meltCrustOpticalChannels = float4(resolvedRoughness, 0.0, solidCrustMask, 0.0);

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedo, shadingNormal, solidMacroNormal, viewDirectionUnit, meltCrustOpticalChannels,
        0.35 * fracturedRockDetail.toksvigVariance * solidCrustMask, 0.0, diffuseSkyAndBounceIrradiance,
        sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample,
        cavityOcclusion, saturate(cavityOcclusion * (1.0 - 0.65 * roofOcclusion) * screenSpaceAmbientOcclusion), 1.0,
        true, 0.0);

    if (solidCrustMask > 0.02 && clearDistanceMeters < 7.0) {
        const float3 fissureRadiance =
            resolveSurfaceEmissionRadiance(field.incandescentRiftKelvin, float4(0.0, 0.0, 0.0, 0.0));
        const float effectiveWidth = max(2.0 * field.dominantRiftHalfWidthMeters, 0.35);
        const float solidAngleFactor =
            (effectiveWidth / sqrt((clearDistanceMeters + 0.26) * (clearDistanceMeters + 0.26) + effectiveWidth * effectiveWidth)) *
            (1.0 - smoothstep(2.4, 6.8, clearDistanceMeters)) * field.detailVisibility * solidCrustMask;
        const float3 fissureLightDirection = normalize(wallTangentUnit + 0.22 * radialUpUnit);
        // Visible-band volcanic glass refractive index n = 1.52..1.57 (midpoint n ~ 1.53 -> F0 = 0.044; Pollack et al. 1973).
        const float vitreousNormalReflectance = 0.044;
        const float microfacetAlpha = clamp(resolvedRoughness * resolvedRoughness, 0.045, 0.88);
        const float specularCoherence = 1.0 - smoothstep(0.22, 0.78, resolvedRoughness);
        float3 fissureDiffuse = float3(0.0, 0.0, 0.0), fissureSpecular = float3(0.0, 0.0, 0.0);
        accumulateDielectricSolidDirectLight(
            shadingNormal, solidMacroNormal, viewDirectionUnit, fissureLightDirection,
            fissureRadiance * (0.36 * solidAngleFactor), microfacetAlpha, 0.06, vitreousNormalReflectance,
            specularCoherence, cavityOcclusion, 1.0, 1.05, fissureDiffuse, fissureSpecular);
        const float rimGrazing = pow(1.0 - saturate(dot(shadingNormal, viewDirectionUnit)), 3.2);
        const float rimFacing = saturate(dot(shadingNormal, wallTangentUnit) * 0.72 + 0.28);
        reflectedRadiance += resolvedAlbedo * fissureDiffuse + fissureSpecular * 0.92 +
            fissureRadiance * (vitreousNormalReflectance * 0.68 * rimGrazing * rimFacing * solidAngleFactor * (1.0 - resolvedRoughness));
    }

    output.reflectedRadianceRgb = reflectedRadiance;
    output.resolvedTemperatureKelvin = lerp(vertexTemperatureKelvin, pixelTemperatureKelvin, activeWeight);
    output.blendWeight = activeWeight;
    return output;
}
