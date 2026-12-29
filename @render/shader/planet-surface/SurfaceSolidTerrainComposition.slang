// Unified solid terrain reflection composer shared by PlanetSurface.frag.slang: routes active molten magma-ocean
// crust through per-pixel Voronoi melt-crust shading and solid terrain through clean primitive material/mixture
// albedo, physical roughness, and crisp geometric normals (zero baked detail texture perturbations).
#pragma once

#include "planet-surface/SurfaceDielectricShading.slang"
#include "planet-surface/SurfaceMagmaCrustShading.slang"
#include "planet-surface/SurfacePhysicalLayerPalettes.slang"

float3 evaluateSolidTerrainReflectedRadiance(
    MagmaCrustShaderUniforms magmaCrustUniforms, Sampler2DArray normalHeightCavityArray,
    Sampler2DArray materialDetailArray, PlanetSurfaceVertexOutput input, uint2 surfaceGridOriginCells,
    uint surfaceCellsPerMeter, float2 chartPositionMeters, float surfaceElevationMeters,
    float shadowOriginElevationMeters, float3 voxelCoordinates, float3 materialDerivativeX, float3 materialDerivativeY,
    float horizontalFootprintMeters, float3 solidMacroNormal, float3 radialUp, float3 viewDirectionUnit,
    float3 sunDirection, float3 directSolarIrradianceOverPi, float3 moonDirectionUnit,
    float3 directMoonIrradianceOverPi, float3 diffuseSkyAndBounceIrradiance,
    SurfaceFlashlightLightSample flashlightSample, float3 chartEastWorld, float3 chartUpWorld, float3 chartSouthWorld,
    float3 baseSurfaceAlbedo, float waterWeight, float eyeDistanceMeters, float roofOcclusion,
    float screenSpaceAmbientOcclusion, bool layeredSurfaceEnabled, out float resolvedEmissionTemperatureKelvinOut
) {
    resolvedEmissionTemperatureKelvinOut = input.surfaceThermalAndMeltCrust.w;
    if (waterWeight >= 0.995) {
        return float3(0.0, 0.0, 0.0);
    }
    const MagmaCrustShadingResult magmaShading = evaluateMagmaCrustSurfaceShading(
        magmaCrustUniforms, normalHeightCavityArray, materialDetailArray, input.surfaceThermalAndMeltCrust,
        baseSurfaceAlbedo, chartPositionMeters, voxelCoordinates, surfaceGridOriginCells, surfaceCellsPerMeter,
        materialDerivativeX, materialDerivativeY, solidMacroNormal, radialUp, viewDirectionUnit, sunDirection,
        directSolarIrradianceOverPi, moonDirectionUnit, directMoonIrradianceOverPi, diffuseSkyAndBounceIrradiance,
        flashlightSample, chartEastWorld, chartUpWorld, chartSouthWorld, horizontalFootprintMeters, eyeDistanceMeters,
        roofOcclusion, screenSpaceAmbientOcclusion);
    resolvedEmissionTemperatureKelvinOut = magmaShading.resolvedTemperatureKelvin;
    if (magmaShading.blendWeight >= 0.99) {
        return magmaShading.reflectedRadianceRgb;
    }

    float4 resolvedOpticalChannels = input.surfaceOpticalChannels;
    resolvedOpticalChannels.y *= 1.0 - smoothstep(0.15, 0.35, shadowOriginElevationMeters - surfaceElevationMeters);

    float3 geometricNormalUnit = solidMacroNormal;
    const float normalDotView = dot(geometricNormalUnit, viewDirectionUnit);
    if (normalDotView < 0.02) {
        geometricNormalUnit = normalize(geometricNormalUnit + viewDirectionUnit * (0.02 - normalDotView));
    }

    float3 shadedAlbedo = clamp(baseSurfaceAlbedo, float3(0.0015, 0.0015, 0.0015), float3(0.98, 0.98, 0.98));
    float resolvedRoughness = clamp(resolvedOpticalChannels.x, 0.14, 0.97);
    float exposedRockFactor = saturate(resolvedOpticalChannels.z);
    float resolvedSnowIceCover = saturate(resolvedOpticalChannels.w);
    float vegetationWeight = 0.0;
    float effectiveFilmWetness = saturate(resolvedOpticalChannels.y);

    const bool evaluateLayeredStack = layeredSurfaceEnabled && (waterWeight < 0.98);
    if (evaluateLayeredStack) {
        const float rawUpwardCosine = dot(solidMacroNormal, radialUp);
        const float slopeGradient = rawUpwardCosine <= 0.05
            ? 10.0
            : (sqrt(max(1.0 - rawUpwardCosine * rawUpwardCosine, 0.0)) / rawUpwardCosine);
        const float exposedBedrockStrata = saturate(resolvedOpticalChannels.z);
        const float rawSnowCover = saturate(resolvedOpticalChannels.w);
        const int soilRegime = int(round(input.chunkLayerRegimesAndIce.y));
        const int vegetationRegime = int(round(input.chunkLayerRegimesAndIce.z));
        const float glacialBlueIceShare = saturate(input.surfaceThermalAndMeltCrust.z);

        const float talusDrive =
            saturate(saturate(input.surfaceLayerCoverAndCurvature.z) * (1.0 - smoothstep(0.62, 0.88, slopeGradient)));
        const float soilDrive = saturate(saturate(input.surfaceLayerCoverAndCurvature.x) *
                                         (1.0 - 0.65 * exposedBedrockStrata) *
                                         (1.0 - smoothstep(0.55, 0.85, slopeGradient)));
        const float vegetationDrive = saturate(saturate(input.surfaceLayerCoverAndCurvature.y) *
                                               (1.0 - 0.75 * exposedBedrockStrata) *
                                               (1.0 - smoothstep(0.48, 0.72, slopeGradient)));
        const float snowDrive = rawSnowCover > 0.005
            ? saturate(rawSnowCover - 0.55 * smoothstep(0.55, 1.15, slopeGradient))
            : 0.0;

        float3 layeredAlbedo = shadedAlbedo;
        float layeredRoughness = clamp(resolvedOpticalChannels.x, 0.25, 0.96);
        float rockExposure = 1.0;

        if (talusDrive > 0.015) {
            const float talusMask = smoothstep(0.36, 0.64, talusDrive);
            const float3 talusAlbedo = max(baseSurfaceAlbedo, float3(0.02, 0.02, 0.02)) * 0.94;
            layeredAlbedo = lerp(layeredAlbedo, talusAlbedo, talusMask);
            layeredRoughness = lerp(layeredRoughness, 0.84, talusMask);
        }
        if (soilRegime > 0 && soilDrive > 0.015) {
            float soilBaseRoughness = 0.90;
            float3 soilPaletteRgb = resolveSoilRegimeAlbedoAndRoughness(soilRegime, soilBaseRoughness);
            if (soilRegime == 1) {
                soilPaletteRgb = lerp(max(baseSurfaceAlbedo, float3(0.03, 0.03, 0.03)) * 0.72, soilPaletteRgb,
                                      smoothstep(0.08, 0.55, vegetationRegime > 0 ? vegetationDrive : 0.0));
            }
            const float soilMask = smoothstep(0.36, 0.64, soilDrive);
            layeredAlbedo = lerp(layeredAlbedo, soilPaletteRgb, soilMask);
            layeredRoughness = lerp(layeredRoughness, soilBaseRoughness, soilMask);
            rockExposure *= (1.0 - soilMask);
        }
        if (vegetationRegime > 0 && vegetationDrive > 0.015) {
            const float3 foliageBaseRgb = resolveVegetationRegimeAlbedo(vegetationRegime);
            const float tuftThreshold = 0.46 + 0.08 * rockExposure;
            const float vegetationMask = smoothstep(tuftThreshold - 0.12, tuftThreshold + 0.12, vegetationDrive);
            layeredAlbedo = lerp(layeredAlbedo, foliageBaseRgb, vegetationMask);
            layeredRoughness = lerp(layeredRoughness, 0.91, vegetationMask);
            rockExposure *= (1.0 - vegetationMask);
            vegetationWeight = vegetationMask;
        }
        resolvedSnowIceCover = 0.0;
        if (snowDrive > 0.015) {
            const float snowMask = smoothstep(0.38, 0.62, snowDrive);
            const float blueIceMask = smoothstep(0.05, 0.65, glacialBlueIceShare);
            const float3 cryosphereAlbedo = lerp(float3(0.82, 0.85, 0.90), float3(0.34, 0.55, 0.69), blueIceMask);
            const float cryosphereRoughness = lerp(0.50, 0.28, blueIceMask);
            layeredAlbedo = lerp(layeredAlbedo, cryosphereAlbedo, snowMask);
            layeredRoughness = lerp(layeredRoughness, cryosphereRoughness, snowMask);
            rockExposure *= (1.0 - snowMask);
            vegetationWeight *= (1.0 - snowMask);
            resolvedSnowIceCover = snowMask;
        }

        const float dryGroundWetness = saturate(resolvedOpticalChannels.y) * (1.0 - resolvedSnowIceCover);
        effectiveFilmWetness = 0.0;
        if (dryGroundWetness > 0.12) {
            const float dampBlend = smoothstep(0.12, 0.70, dryGroundWetness);
            layeredAlbedo *= lerp(1.0, 0.56, smoothstep(0.12, 0.65, dryGroundWetness) * (1.0 - 0.45 * vegetationWeight));
            const float dampMineralRoughness = lerp(layeredRoughness, 0.48, dampBlend);
            const float dampTurfRoughness = lerp(layeredRoughness, max(layeredRoughness * 0.85, 0.74), dampBlend);
            const float dampRoughness = lerp(dampMineralRoughness, dampTurfRoughness, vegetationWeight);
            const float poolingFilm = smoothstep(0.45, 0.85, dryGroundWetness) *
                (1.0 - smoothstep(0.16, 0.40, slopeGradient)) * (1.0 - 0.95 * vegetationWeight);
            layeredRoughness = lerp(dampRoughness, 0.14, poolingFilm);
            effectiveFilmWetness = lerp(smoothstep(0.12, 0.30, dryGroundWetness) * dryGroundWetness * 0.35, 1.0,
                                        poolingFilm) * (1.0 - 0.85 * vegetationWeight);
        }

        shadedAlbedo = min(lerp(layeredAlbedo, baseSurfaceAlbedo, waterWeight), float3(0.98, 0.98, 0.98));
        resolvedRoughness = layeredRoughness;
        exposedRockFactor = rockExposure * exposedBedrockStrata;
    }

    const float4 finalOpticalChannels =
        float4(resolvedRoughness, effectiveFilmWetness, exposedRockFactor, resolvedSnowIceCover);
    const float3 solidRadiance = evaluateDielectricSolidSurfaceRadiance(
        shadedAlbedo, geometricNormalUnit, solidMacroNormal, viewDirectionUnit, finalOpticalChannels, 0.0, 0.0,
        diffuseSkyAndBounceIrradiance, sunDirection, directSolarIrradianceOverPi, moonDirectionUnit,
        directMoonIrradianceOverPi, flashlightSample, 1.0,
        saturate((1.0 - 0.65 * roofOcclusion) * screenSpaceAmbientOcclusion), 1.0, evaluateLayeredStack,
        vegetationWeight);

    return magmaShading.blendWeight > 0.0
        ? lerp(solidRadiance, magmaShading.reflectedRadianceRgb, magmaShading.blendWeight)
        : solidRadiance;
}
