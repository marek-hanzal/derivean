// Data-driven per-pixel triplanar procedural material shading for unified deferred terrain shading:
// preserves authoritative CPU mineralogy chromaticity, perturbs normals via Mikkelsen (2010/2020) surface-gradient
// projection, folds sub-pixel slope variance via Toksvig (2005), drives micro-basin-first wetness pooling (Lekner &
// Dorf 1988), and populates micro-cavity AO, grazing-sun height micro-shadowing, velvet scatter, and crystal glints.
// Operates strictly on analytical ray-differential footprints and curvature (ZERO ddx/ddy quad bleeding).
#pragma once

#include "planet-surface/SurfaceMicrostructureTable.slang"
#include "planet-surface/SurfaceProceduralWeathering.slang"
#include "planet-surface/SurfaceTriplanarMicrostructure.slang"
#include "world/OctahedralNormalEncoding.slang"

struct ResolvedTerrainMatterInputs {
    float3 materialCoordinatesMeters;
    float3 linearAlbedoRgb;
    float bakedVolumetricOcclusion;
    float4 primarySurfaceWeights;
    float4 cryosphereAndSandWeights;
    float4 bedrockLithologyWeights;
    float roughness;
    float wetness;
    float stratigraphicBandPhase;
    float surfaceTemperatureKelvin;
    float moltenPlateWeight;
    float waterContactProximity;
    float stratigraphicHeightMeters;
    float fractureProximity;
    float horizontalFootprintMeters;
    float verticalFootprintMeters;
    float isotropicFootprintMeters;
    float stratigraphicFootprintMeters;
    float3 stratigraphicGradientDirectionChart;
    float stratigraphicDipExposure;
    float analyticalScaledCurvature;
};

struct VolumetricMatterShadingResult {
    float3 albedoRgb;
    float3 perturbedNormalUnit;
    float4 resolvedOpticalChannels;
    float unresolvedNormalVariance;
    float snowCrystalSparkle;
    float cavityAmbientOcclusion;
    float directHeightMicroShadow;
    float vegetationVelvetWeight;
    float metallic;
};

VolumetricMatterShadingResult evaluateVolumetricMatterShading(
    ResolvedTerrainMatterInputs input, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float eyeDistanceMeters, float ambientOcclusion, uint4 surfaceGrid,
    float4 weatheringAndHazeParameters
) {
    const float bedrockWeight = saturate(input.primarySurfaceWeights.x);
    const float snowFirnWeight = saturate(input.cryosphereAndSandWeights.x);
    const float glacialBlueIceWeight = saturate(input.cryosphereAndSandWeights.y);
    const float snowIceCover = saturate(snowFirnWeight + glacialBlueIceWeight);

    // Orthonormal chart-curved tangent basis shared across deferred surface shading channels.
    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(radialUpUnit, eastTangentUnit, southTangentUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, eastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, southTangentUnit));
    const float3 viewDirectionChartUnit = float3(
        dot(viewDirectionUnit, eastTangentUnit), dot(viewDirectionUnit, radialUpUnit),
        dot(viewDirectionUnit, southTangentUnit));

    const float horizontalFootprintMeters = max(input.horizontalFootprintMeters, 1.0e-3);
    const float verticalFootprintMeters = max(input.verticalFootprintMeters, 1.0e-3);
    const float isotropicFootprintMeters = max(input.isotropicFootprintMeters, 1.0e-3);
    const float stratigraphicFootprintMeters = max(input.stratigraphicFootprintMeters, 1.0e-3);

    const SurfaceMicrostructureParameters microstructureParameters = resolveBlendedSurfaceMicrostructure(
        input.primarySurfaceWeights, input.cryosphereAndSandWeights, input.bedrockLithologyWeights);
    const SurfaceTriplanarMicrostructureSample microstructure = evaluateSurfaceTriplanarMicrostructure(
        microstructureParameters, input.materialCoordinatesMeters, surfaceGrid, surfaceNormalChartUnit,
        sunDirectionChartUnit, viewDirectionChartUnit, saturate(input.stratigraphicBandPhase),
        input.stratigraphicHeightMeters, input.stratigraphicGradientDirectionChart,
        saturate(input.stratigraphicDipExposure), saturate(input.fractureProximity), horizontalFootprintMeters,
        stratigraphicFootprintMeters, isotropicFootprintMeters, eyeDistanceMeters, snowIceCover);

    // Preserve authoritative CPU mineralogy hue: strictly apply subtle multiplicative luminance/mineral breakup.
    const float albedoModulation =
        clamp(1.0 + microstructureParameters.albedoContrastAmplitude * microstructure.albedoGrainSignal, 0.86, 1.14);
    float3 shadedAlbedo = clamp(input.linearAlbedoRgb * albedoModulation, float3(0.0015), float3(0.96));
    float resolvedRoughness = clamp(input.roughness + microstructure.roughnessDelta, 0.12, 0.97);

    // Micro-basin-first wetness response (Lekner & Dorf 1988): water pools in recessed micro-cavities first with
    // glossy specular film and smoothed micro-normals while raised mineral crests stay damp and rougher.
    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float wetness = saturate(input.wetness);
    const float dryGroundWetness = wetness * (1.0 - snowIceCover);
    const float organicVelvetFraction = saturate(microstructureParameters.velvetScatterWeight);
    float effectiveFilmWetness = 0.0;
    float wetNormalFlattening = 1.0;
    if (dryGroundWetness > 0.10) {
        const float microBasinMask = 1.0 - smoothstep(-0.52, 0.32, microstructure.combinedMicroHeight);
        const float dampBlend = smoothstep(0.10, 0.68, dryGroundWetness);
        const float darkeningFactor =
            lerp(1.0, 0.54, smoothstep(0.10, 0.65, dryGroundWetness) * (1.0 - 0.44 * organicVelvetFraction));
        shadedAlbedo *= lerp(1.0, darkeningFactor, 0.85 + 0.15 * microBasinMask);

        const float dampMineralRoughness = lerp(resolvedRoughness, 0.48, dampBlend);
        const float dampOrganicRoughness = lerp(resolvedRoughness, max(resolvedRoughness * 0.85, 0.72), dampBlend);
        const float dampCrestRoughness = lerp(dampMineralRoughness, dampOrganicRoughness, organicVelvetFraction);
        const float localBasinWetness = saturate(dryGroundWetness + 0.28 * microBasinMask - 0.14);
        const float poolingFilm = smoothstep(0.38, 0.82, localBasinWetness) *
            (1.0 - smoothstep(0.18, 0.48, slopeGradient)) * (1.0 - 0.90 * organicVelvetFraction);
        resolvedRoughness = lerp(dampCrestRoughness, 0.12, poolingFilm);
        effectiveFilmWetness = lerp(smoothstep(0.10, 0.30, dryGroundWetness) * dryGroundWetness * 0.38, 1.0,
                                    poolingFilm) * (1.0 - 0.85 * organicVelvetFraction);
        wetNormalFlattening = 1.0 - 0.68 * poolingFilm;
    }

    // Geometry-driven curvature wear, crevice accumulation, vertical mineral varnish streaks, and wet contact band.
    const float combinedStructuralOcclusion =
        saturate(microstructure.cavityAmbientOcclusion * min(saturate(input.bakedVolumetricOcclusion), ambientOcclusion));
    const SurfaceProceduralWeatheringResult weathering = applyProceduralSurfaceWeathering(
        shadedAlbedo, resolvedRoughness, effectiveFilmWetness, wetNormalFlattening, wetness,
        input.waterContactProximity, input.fractureProximity, microstructure.combinedMicroHeight,
        microstructure.cavityAmbientOcclusion, combinedStructuralOcclusion, organicVelvetFraction, bedrockWeight,
        snowIceCover, saturate(input.moltenPlateWeight), input.surfaceTemperatureKelvin,
        input.materialCoordinatesMeters, input.stratigraphicHeightMeters, surfaceGrid, surfaceNormalUnit, radialUpUnit,
        input.analyticalScaledCurvature, horizontalFootprintMeters, verticalFootprintMeters,
        weatheringAndHazeParameters);
    shadedAlbedo = weathering.albedoRgb;
    resolvedRoughness = weathering.roughness;
    effectiveFilmWetness = weathering.effectiveFilmWetness;
    wetNormalFlattening = weathering.wetNormalFlattening;

    // Mikkelsen (2010, 2020) surface-gradient normal perturbation modulated by Rest Areas and weathered edge bevel.
    const float restAreaDetailActivity = evaluateRestAreaDetailActivity(
        input.materialCoordinatesMeters, surfaceGrid, input.waterContactProximity, saturate(rawUpwardCosine),
        snowIceCover);
    const float3 combinedChartHeightGradient =
        microstructure.chartSpaceHeightGradient * (restAreaDetailActivity * weathering.edgeBevelNormalSoftening) +
        weathering.macroChartHeightGradient;
    const float3 worldHeightGradient =
        combinedChartHeightGradient.x * eastTangentUnit +
        combinedChartHeightGradient.y * radialUpUnit +
        combinedChartHeightGradient.z * southTangentUnit;
    const float3 rawTangentGradient =
        (worldHeightGradient - surfaceNormalUnit * dot(worldHeightGradient, surfaceNormalUnit)) * wetNormalFlattening;
    const float rawTangentMagnitude = length(rawTangentGradient);
    const float clampedTangentMagnitude = min(rawTangentMagnitude, 0.88);
    const float3 boundedTangentGradient = rawTangentMagnitude > 1.0e-5
        ? (rawTangentGradient * (clampedTangentMagnitude / rawTangentMagnitude))
        : float3(0.0, 0.0, 0.0);

    float3 perturbedNormalUnit = normalize(surfaceNormalUnit - boundedTangentGradient);
    const float normalDotView = dot(perturbedNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.04) {
        perturbedNormalUnit = normalize(perturbedNormalUnit + viewDirectionUnit * (0.04 - normalDotView));
    }

    const float physicalMicroGlint = evaluatePhysicalSurfaceMicroGlint(
        input.materialCoordinatesMeters, surfaceGrid, perturbedNormalUnit, eastTangentUnit, radialUpUnit,
        southTangentUnit, viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, isotropicFootprintMeters,
        snowIceCover, effectiveFilmWetness, organicVelvetFraction, input.surfaceTemperatureKelvin,
        saturate(input.moltenPlateWeight));

    VolumetricMatterShadingResult result;
    result.albedoRgb = min(shadedAlbedo, float3(0.98, 0.98, 0.98));
    result.perturbedNormalUnit = perturbedNormalUnit;
    result.resolvedOpticalChannels = float4(resolvedRoughness, effectiveFilmWetness, bedrockWeight, snowIceCover);
    result.unresolvedNormalVariance = microstructure.unresolvedNormalVariance * wetNormalFlattening;
    result.snowCrystalSparkle = max(microstructure.snowCrystalSparkle * (1.0 - smoothstep(18.0, 60.0, eyeDistanceMeters)) * 0.45,
                                    physicalMicroGlint);
    result.cavityAmbientOcclusion = microstructure.cavityAmbientOcclusion;
    result.directHeightMicroShadow = microstructure.directHeightMicroShadow;
    result.vegetationVelvetWeight = organicVelvetFraction;
    result.metallic = 0.0;
    return result;
}
