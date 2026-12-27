// Physical dielectric melt-crust optical fragment shading driven strictly by authoritative CPU/GPU melt-crust
// thermal state and vertex matteAlbedo (zero shader-invented temperatures). Combines isotropic fractured rock and
// vesicular crust micro-relief (Layers 0 & 4) with micro-POM, stepped fissure-rim normal bevels, and directional
// incandescent fissure-rim specular reflection (Hon et al. 1994; Solomatov 2000; Pollack, Toon & Khare 1973; docs/credits.md).
#pragma once

#include "planet-surface/SurfaceBakedDetailSampling.slang"
#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceMagmaCrustField.slang"
#include "planet-surface/SurfaceMagmaMoltenConvection.slang"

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
    const float thermalActivationRamp = smoothstep(solidusKelvin, solidusKelvin + 80.0, bulkTemperatureKelvin);
    const float activeWeight = authoritativePlateWeight * distanceBlend * thermalActivationRamp;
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

    const float liquidExposure = max(field.combinedRiftFactor, field.combinedFounderingFraction);
    const float solidCrustMask = (1.0 - smoothstep(0.16, 0.68, liquidExposure)) * (1.0 - field.meltoutFraction);
    const float basePixelTemperatureKelvin =
        clamp(field.surfaceTemperatureKelvin, field.crustFloorKelvin, bulkTemperatureKelvin);
    const MagmaMoltenConvectionSample convection = evaluateMagmaMoltenConvection(
        magmaUniforms.scales[0], deltaWorldMeters, chartEastWorld, chartUpWorld, chartSouthWorld, radialUpUnit,
        magmaUniforms.stateParameters.y, visibilityFootprint, eyeDistanceMeters, liquidExposure, field.riftCoreDepth,
        solidCrustMask, field.nearRiftEmberProximity, field.combinedSlabAgeUnit, fracturedRockDetail.height,
        fracturedRockDetail.cavityAmbientOcclusion, field.incandescentRiftKelvin, bulkTemperatureKelvin,
        field.crustFloorKelvin, basePixelTemperatureKelvin, field.meltoutFraction, detailFrame.fineStochasticFade);
    const float pixelTemperatureKelvin = convection.resolvedTemperatureKelvin;

    // C1-smooth multi-edge rim bevel + viscous molten surface convection ripples (zero Voronoi medial-axis snaps).
    const float3 rawRimChart = float3(dot(field.rimNormalPerturbationWorld, chartEastWorld),
                                      dot(field.rimNormalPerturbationWorld, chartUpWorld),
                                      dot(field.rimNormalPerturbationWorld, chartSouthWorld));
    const float3 rimNormalPerturbation =
        (rawRimChart - radialUpUnit * dot(rawRimChart, radialUpUnit)) * (solidCrustMask * field.detailVisibility);
    const float3 detailWorldTilt =
        (fracturedRockDetail.normalTiltChart.x * detailFrame.eastTangentUnit +
         fracturedRockDetail.normalTiltChart.y * detailFrame.radialUpUnit +
         fracturedRockDetail.normalTiltChart.z * detailFrame.southTangentUnit) * (1.42 * solidCrustMask);
    const float3 moltenWorldTilt =
        (convection.moltenNormalTiltChart.x * detailFrame.eastTangentUnit +
         convection.moltenNormalTiltChart.y * detailFrame.radialUpUnit +
         convection.moltenNormalTiltChart.z * detailFrame.southTangentUnit) * (1.0 - solidCrustMask);
    const float3 combinedTilt = detailWorldTilt + moltenWorldTilt + rimNormalPerturbation;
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
    const float3 moltenSkinAlbedo = safeBaseAlbedo * convection.moltenAlbedoScale;
    const float3 resolvedAlbedo = lerp(moltenSkinAlbedo, chilledCrustAlbedo, solidCrustMask);
    const float vitreousCrustRoughness = clamp(
        0.42 + 0.44 * (fracturedRockDetail.roughnessOffset - 0.5) - 0.16 * fracturedRockDetail.edgeWear, 0.22, 0.88);
    const float resolvedRoughness = lerp(convection.moltenRoughness, vitreousCrustRoughness, solidCrustMask);
    const float cavityOcclusion =
        lerp(1.0, clamp(fracturedRockDetail.cavityAmbientOcclusion, 0.18, 1.0), solidCrustMask);
    const float4 meltCrustOpticalChannels = float4(resolvedRoughness, 0.0, solidCrustMask, 0.0);

    float3 reflectedRadiance = evaluateDielectricSolidSurfaceRadiance(
        resolvedAlbedo, shadingNormal, solidMacroNormal, viewDirectionUnit, meltCrustOpticalChannels,
        0.35 * fracturedRockDetail.toksvigVariance * solidCrustMask, 0.0, diffuseSkyAndBounceIrradiance,
        sunDirectionUnit, directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, flashlightSample,
        cavityOcclusion, saturate(cavityOcclusion * (1.0 - 0.65 * roofOcclusion) * screenSpaceAmbientOcclusion), 1.0,
        true, 0.0);

    // Smooth all-neighbor radiative illumination from recessed incandescent rifts onto chilled basalt margins:
    // direct rift rays arrive strictly horizontally (fluxDirectionUnit in the tangent plane) so flat upward-facing
    // plate interiors are geometrically occluded from recessed magma below the lip while tilted fissure banks and
    // micro-facets facing the rift catch warm diffuse and vitreous volcanic-glass specular glints; hot overhead
    // fissure haze and opposing-bank scatter supply soft omnidirectional wrap bounce.
    const float totalFissureExposure = min(field.fissureTotalSolidAngle, 1.35) * field.detailVisibility * solidCrustMask;
    if (totalFissureExposure > 1.0e-3) {
        const float coreRadianceTemperature = min(field.incandescentRiftKelvin, bulkTemperatureKelvin);
        const float3 fissureRadiance =
            resolveSurfaceEmissionRadiance(coreRadianceTemperature, float4(0.0, 0.0, 0.0, 0.0));
        const float3 rawFluxChart = float3(dot(field.fissureFluxVectorWorld, chartEastWorld),
                                           dot(field.fissureFluxVectorWorld, chartUpWorld),
                                           dot(field.fissureFluxVectorWorld, chartSouthWorld));
        const float3 fluxTangent = rawFluxChart - radialUpUnit * dot(rawFluxChart, radialUpUnit);
        const float rawFluxLength = length(fluxTangent);
        const float fluxMagnitude =
            (rawFluxLength / (1.0 + 0.45 * rawFluxLength)) * field.detailVisibility * solidCrustMask;
        // Visible-band volcanic glass refractive index n = 1.52..1.57 (midpoint n ~ 1.53 -> F0 = 0.044; Pollack et al. 1973).
        const float vitreousNormalReflectance = 0.044;
        if (fluxMagnitude > 1.0e-4) {
            const float3 fluxDirectionUnit = fluxTangent / max(rawFluxLength, 1.0e-5);
            const float microfacetAlpha = clamp(resolvedRoughness * resolvedRoughness, 0.055, 0.88);
            const float specularCoherence = 1.0 - smoothstep(0.22, 0.78, resolvedRoughness);
            float3 fissureDiffuse = float3(0.0, 0.0, 0.0), fissureSpecular = float3(0.0, 0.0, 0.0);
            accumulateDielectricSolidDirectLight(
                shadingNormal, solidMacroNormal, viewDirectionUnit, fluxDirectionUnit,
                fissureRadiance * (0.58 * fluxMagnitude), microfacetAlpha, 0.08, vitreousNormalReflectance,
                specularCoherence, cavityOcclusion, 1.0, 1.05, fissureDiffuse, fissureSpecular);
            const float rimGrazing = pow(1.0 - saturate(dot(shadingNormal, viewDirectionUnit)), 3.2);
            const float rimFacing = saturate(dot(shadingNormal, fluxDirectionUnit));
            reflectedRadiance += resolvedAlbedo * fissureDiffuse + fissureSpecular * 0.92 +
                fissureRadiance * (vitreousNormalReflectance * 0.80 * rimGrazing * rimFacing * fluxMagnitude * (1.0 - resolvedRoughness));
        }
        const float overheadHazeBounceExposure = max(totalFissureExposure - 0.50 * fluxMagnitude, 0.0);
        reflectedRadiance += resolvedAlbedo * fissureRadiance * (0.24 * overheadHazeBounceExposure * cavityOcclusion);
    }

    output.reflectedRadianceRgb = reflectedRadiance;
    output.resolvedTemperatureKelvin = lerp(vertexTemperatureKelvin, pixelTemperatureKelvin, activeWeight);
    output.blendWeight = activeWeight;
    return output;
}
