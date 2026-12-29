// Data-driven per-pixel triplanar procedural material shading for unified CDLOD and 3D Dual Contouring terrain:
// preserves authoritative CPU mineralogy chromaticity, perturbs normals via Mikkelsen (2010/2020) surface-gradient
// projection, folds sub-pixel slope variance via Toksvig (2005), drives micro-basin-first wetness pooling (Lekner &
// Dorf 1988), and populates micro-cavity AO, grazing-sun height micro-shadowing, velvet scatter, and crystal glints.
#pragma once

#include "planet-surface/SurfaceMicrostructureTable.slang"
#include "planet-surface/SurfaceProceduralWeathering.slang"
#include "planet-surface/SurfaceTriplanarMicrostructure.slang"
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
    VolumetricTerrainVertexOutput input, float3 surfaceNormalUnit, float3 radialUpUnit, float3 viewDirectionUnit,
    float3 sunDirectionUnit, float eyeDistanceMeters, float screenSpaceOcclusion, float3 materialDerivativeX,
    float3 materialDerivativeY, float3 worldPositionDerivativeX, float3 worldPositionDerivativeY,
    float3 worldNormalDerivativeX, float3 worldNormalDerivativeY, float stratigraphicOffsetDerivativeX,
    float stratigraphicOffsetDerivativeY, uint4 surfaceGrid, float4 weatheringAndHazeParameters
) {
    const float bedrockWeight = saturate(input.primarySurfaceWeights.x);
    const float snowFirnWeight = saturate(input.cryosphereAndSandWeights.x);
    const float glacialBlueIceWeight = saturate(input.cryosphereAndSandWeights.y);
    const float snowIceCover = saturate(snowFirnWeight + glacialBlueIceWeight);

    // Orthonormal chart-curved tangent basis matching VolumetricTerrainCommon.slang bit-for-bit.
    const float3 eastTangentUnit = normalize(float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x);
    const float3 southTangentUnit = cross(eastTangentUnit, radialUpUnit);
    const float3 surfaceNormalChartUnit = float3(
        dot(surfaceNormalUnit, eastTangentUnit), dot(surfaceNormalUnit, radialUpUnit),
        dot(surfaceNormalUnit, southTangentUnit));
    const float3 sunDirectionChartUnit = float3(
        dot(sunDirectionUnit, eastTangentUnit), dot(sunDirectionUnit, radialUpUnit),
        dot(sunDirectionUnit, southTangentUnit));
    const float3 viewDirectionChartUnit = float3(
        dot(viewDirectionUnit, eastTangentUnit), dot(viewDirectionUnit, radialUpUnit),
        dot(viewDirectionUnit, southTangentUnit));

    // Pixel footprint in meters derived strictly from uniform screen-space derivatives passed from fragmentMain.
    const float horizontalFootprintMeters =
        max(max(length(materialDerivativeX.xz), length(materialDerivativeY.xz)), 1.0e-3);
    const float verticalFootprintMeters = max(max(abs(materialDerivativeX.y), abs(materialDerivativeY.y)), 1.0e-3);
    const float isotropicFootprintMeters = max(max(length(materialDerivativeX), length(materialDerivativeY)), 1.0e-3);

    // Seamless 3D warped stratigraphic coordinate across Band A and Band B (0.0 offset preserves legacy parity).
    const float stratigraphicHeightOffsetMeters = input.moltenCrustParameters.z;
    const float vertexFractureProximity = saturate(input.moltenCrustParameters.w);
    const bool hasCustomStratigraphicCoordinate =
        abs(stratigraphicHeightOffsetMeters) > 1.0e-4 || abs(stratigraphicOffsetDerivativeX) > 1.0e-4 ||
        abs(stratigraphicOffsetDerivativeY) > 1.0e-4;
    const float stratigraphicHeightMeters = input.materialCoordinatesMeters.y + stratigraphicHeightOffsetMeters;
    float stratigraphicFootprintMeters = verticalFootprintMeters;
    float3 stratigraphicGradientDirectionChart = float3(0.0, 1.0, 0.0);
    float stratigraphicDipExposure = 0.0;
    if (hasCustomStratigraphicCoordinate) {
        const float stratigraphicDerivativeX = materialDerivativeX.y + stratigraphicOffsetDerivativeX;
        const float stratigraphicDerivativeY = materialDerivativeY.y + stratigraphicOffsetDerivativeY;
        stratigraphicFootprintMeters =
            max(max(abs(stratigraphicDerivativeX), abs(stratigraphicDerivativeY)), 1.0e-3);
        const float3 crossY = cross(surfaceNormalChartUnit, materialDerivativeY);
        const float3 crossX = cross(materialDerivativeX, surfaceNormalChartUnit);
        const float determinant = dot(materialDerivativeX, crossY);
        if (abs(determinant) > 1.0e-6) {
            const float3 rawTangentGradient =
                (stratigraphicDerivativeX * crossY + stratigraphicDerivativeY * crossX) / determinant;
            const float gradientMagnitude = length(rawTangentGradient);
            const float clampedMagnitude = min(gradientMagnitude, 1.25);
            if (gradientMagnitude > 1.0e-5) {
                stratigraphicGradientDirectionChart = rawTangentGradient * (clampedMagnitude / gradientMagnitude);
                stratigraphicDipExposure = saturate(clampedMagnitude);
            }
        }
    }

    const SurfaceMicrostructureParameters microstructureParameters = resolveBlendedSurfaceMicrostructure(
        input.primarySurfaceWeights, input.cryosphereAndSandWeights, input.bedrockLithologyWeights);
    const SurfaceTriplanarMicrostructureSample microstructure = evaluateSurfaceTriplanarMicrostructure(
        microstructureParameters, input.materialCoordinatesMeters, surfaceGrid, surfaceNormalChartUnit,
        sunDirectionChartUnit, viewDirectionChartUnit, saturate(input.opticalStrataAndTemperature.z),
        stratigraphicHeightMeters, stratigraphicGradientDirectionChart, stratigraphicDipExposure,
        vertexFractureProximity, horizontalFootprintMeters, stratigraphicFootprintMeters, isotropicFootprintMeters,
        eyeDistanceMeters, snowIceCover);

    // Preserve authoritative CPU mineralogy hue: strictly apply subtle multiplicative luminance/mineral breakup.
    const float albedoModulation =
        clamp(1.0 + microstructureParameters.albedoContrastAmplitude * microstructure.albedoGrainSignal, 0.74, 1.26);
    float3 shadedAlbedo =
        clamp(input.linearAlbedoAndBakedOcclusion.xyz * albedoModulation, float3(0.0015), float3(0.96));
    float resolvedRoughness = clamp(input.opticalStrataAndTemperature.x + microstructure.roughnessDelta, 0.12, 0.97);

    // Micro-basin-first wetness response (Lekner & Dorf 1988): water pools in recessed micro-cavities first with
    // glossy specular film and smoothed micro-normals while raised mineral crests stay damp and rougher.
    const float rawUpwardCosine = dot(surfaceNormalUnit, radialUpUnit);
    const float slopeGradient = rawUpwardCosine <= 0.05
        ? 10.0
        : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
    const float wetness = saturate(input.opticalStrataAndTemperature.y);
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
        saturate(microstructure.cavityAmbientOcclusion * min(saturate(input.linearAlbedoAndBakedOcclusion.w), screenSpaceOcclusion));
    const SurfaceProceduralWeatheringResult weathering = applyProceduralSurfaceWeathering(
        shadedAlbedo, resolvedRoughness, effectiveFilmWetness, wetNormalFlattening, wetness,
        input.moltenCrustParameters.y, vertexFractureProximity, microstructure.combinedMicroHeight,
        microstructure.cavityAmbientOcclusion, combinedStructuralOcclusion, organicVelvetFraction, bedrockWeight,
        snowIceCover, saturate(input.moltenCrustParameters.x), input.opticalStrataAndTemperature.w,
        input.materialCoordinatesMeters, stratigraphicHeightMeters, surfaceGrid, surfaceNormalUnit, radialUpUnit,
        viewDirectionUnit, eyeDistanceMeters, worldPositionDerivativeX, worldPositionDerivativeY,
        worldNormalDerivativeX, worldNormalDerivativeY, horizontalFootprintMeters, verticalFootprintMeters,
        weatheringAndHazeParameters);
    shadedAlbedo = weathering.albedoRgb;
    resolvedRoughness = weathering.roughness;
    effectiveFilmWetness = weathering.effectiveFilmWetness;
    wetNormalFlattening = weathering.wetNormalFlattening;

    // Mikkelsen (2010, 2020) surface-gradient normal perturbation projected onto the curved tangent plane.
    const float3 worldHeightGradient =
        microstructure.chartSpaceHeightGradient.x * eastTangentUnit +
        microstructure.chartSpaceHeightGradient.y * radialUpUnit +
        microstructure.chartSpaceHeightGradient.z * southTangentUnit;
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
        snowIceCover, effectiveFilmWetness, organicVelvetFraction, input.opticalStrataAndTemperature.w,
        saturate(input.moltenCrustParameters.x));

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
    return result;
}
