// Pass 4 (Deferred #632 PBR Cache + AgX Display): shades Pass 2/3 GeometrySamples via 100% production @render/shader/
// ProceduralPbrTextureCache triplanar Toksvig tiles, DeferredTerrainMatterShading (with Height-Blend + porosity
// Lekner & Dorf wetness + procedural weathering), SurfaceDielectricShading, and 16.5 EV AgX Punchy display transform.

#define DERIVEAN_DEFERRED_FAST_FROXEL_ONLY

#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"
#include "visibility-buffer/DeferredSurfaceChannelShading.slang"
#include "world/CameraDisplayTransform.slang"
#include "CatalogTurntableFrameTypes.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space3);
ConstantBuffer<ProceduralPbrCacheUniforms> proceduralPbrCacheUniforms : register(b1, space3);
ByteAddressBuffer geometrySamples : register(t2, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<ProceduralPbrCacheUniforms> proceduralPbrCacheUniforms;
StructuredBuffer<CatalogTurntableGeometrySample> geometrySamples;
#endif

[[vk::binding(0, 2)]] Sampler2DArray<half4> proceduralPbrAlbedoHeightArray : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2DArray<half4> proceduralPbrNormalRoughnessOcclusionArray : register(t1, space2) : register(s1, space2);

#include "visibility-buffer/DeferredTerrainMatterShading.slang"

struct CatalogTurntableFragmentInput {
    float4 clipPosition : SV_Position;
    float2 viewportNormalizedPosition : TEXCOORD0;
};

CatalogTurntableGeometrySample loadCatalogGeometrySample(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return geometrySamples.Load<CatalogTurntableGeometrySample>(pixelLinearIndex * 64u);
#else
    return geometrySamples[pixelLinearIndex];
#endif
}

float3 evaluateStudioBackdropRadiance(float3 rayDirectionUnit) {
    const float verticalSine = rayDirectionUnit.y;
    const float3 zenithColor = frameUniforms.skyZenithIrradianceAndPlinthRadius.xyz * 0.72;
    const float3 horizonColor = frameUniforms.skyHorizonIrradianceAndPlinthGridSpacing.xyz * 0.62;
    const float3 floorBackdropColor = float3(0.055, 0.062, 0.072);

    float3 skyRadiance = verticalSine >= 0.0
        ? lerp(horizonColor, zenithColor, pow(max(saturate(verticalSine), 1.0e-5), 0.58))
        : lerp(horizonColor * 0.65, floorBackdropColor, pow(max(saturate(-verticalSine), 1.0e-5), 0.45));

    const float sunCosine = saturate(dot(rayDirectionUnit, frameUniforms.sunDirectionAndElevationSine.xyz));
    const float broadHalo = pow(max(sunCosine, 1.0e-5), 8.0) * 0.16;
    const float tightSolarGlow = pow(max(sunCosine, 1.0e-5), 180.0) * 0.65;
    skyRadiance += frameUniforms.sunIrradianceOverPiAndWetness.xyz * (broadHalo + tightSolarGlow) *
                   smoothstep(-0.08, 0.10, verticalSine);
    return max(skyRadiance, float3(0.0, 0.0, 0.0));
}

float3 shadeCatalogPlinthSurface(float3 hitPointMeters, float3 plinthNormalUnit, float3 viewDirectionUnit,
                                 float shadowVisibility, float contactOcclusion, float pixelConeRadiusMeters) {
    const float plinthRadius = frameUniforms.skyZenithIrradianceAndPlinthRadius.w;
    const float gridSpacing = max(frameUniforms.skyHorizonIrradianceAndPlinthGridSpacing.w, 0.1);
    const float radialDistance = length(hitPointMeters.xz);
    const float radialRatio = saturate(radialDistance / max(plinthRadius, 0.5));

    float gridLineWeight = 0.0;
    if (plinthNormalUnit.y > 0.75) {
        const float2 gridCycle = abs(frac(hitPointMeters.xz / gridSpacing + 0.5) - 0.5) * gridSpacing;
        const float nearestGridMeters = min(gridCycle.x, gridCycle.y);
        const float lineWidthMeters = max(pixelConeRadiusMeters * 1.4, gridSpacing * 0.018);
        const float cartesianGrid = 1.0 - smoothstep(0.0, lineWidthMeters, nearestGridMeters);
        const float ringDistance = abs(radialDistance - plinthRadius * 0.92);
        const float rimRing = 1.0 - smoothstep(0.0, lineWidthMeters * 1.5, ringDistance);
        gridLineWeight = max(cartesianGrid * 0.35, rimRing * 0.65) * (1.0 - smoothstep(0.88, 0.98, radialRatio));
    }

    const float3 basePlinthAlbedo = lerp(float3(0.092, 0.098, 0.108), float3(0.068, 0.074, 0.084), radialRatio);
    const float3 plinthAlbedo = lerp(basePlinthAlbedo, float3(0.18, 0.21, 0.24), gridLineWeight);
    const float3 sunDirectionUnit = frameUniforms.sunDirectionAndElevationSine.xyz;
    const float3 skyIrradiance = lerp(frameUniforms.groundBounceIrradianceAndClayGeometryMode.xyz,
                                      frameUniforms.skyZenithIrradianceAndPlinthRadius.xyz,
                                      0.5 + 0.5 * plinthNormalUnit.y);
    SurfaceFlashlightLightSample disabledFlashlight;
    disabledFlashlight.directionToLightUnit = float3(0.0, 1.0, 0.0);
    disabledFlashlight.incidentIrradianceRgb = float3(0.0, 0.0, 0.0);
    disabledFlashlight.valid = 0.0;

    return evaluateDielectricSolidSurfaceRadiance(
        plinthAlbedo, plinthNormalUnit, plinthNormalUnit, viewDirectionUnit, float4(0.82, 0.0, 0.0, 0.0), 0.0, 0.0,
        skyIrradiance, sunDirectionUnit, frameUniforms.sunIrradianceOverPiAndWetness.xyz * shadowVisibility,
        float3(0.0, 1.0, 0.0), float3(0.0, 0.0, 0.0), disabledFlashlight, 1.0, contactOcclusion, 1.0, true, 0.0);
}

[shader("fragment")]
float4 fragmentMain(CatalogTurntableFragmentInput input) : SV_Target {
    const uint viewportWidth = uint(max(frameUniforms.viewportOriginAndSizePixels.z, 1.0));
    const uint viewportHeight = uint(max(frameUniforms.viewportOriginAndSizePixels.w, 1.0));
    const float2 localPixel =
        floor(input.clipPosition.xy - frameUniforms.viewportOriginAndSizePixels.xy);
    const uint pixelCoordinateX = min(uint(max(localPixel.x, 0.0)), viewportWidth - 1u);
    const uint pixelCoordinateY = min(uint(max(localPixel.y, 0.0)), viewportHeight - 1u);
    const uint pixelLinearIndex = pixelCoordinateY * viewportWidth + pixelCoordinateX;

    const CatalogTurntableGeometrySample geometrySample = loadCatalogGeometrySample(pixelLinearIndex);
    const float4 packedFactors = unpackUnorm8x4Words(asuint(geometrySample.geometricNormalAndLightingFactors.w));
    const float shadowVisibility = packedFactors.x;
    const float ambientOcclusion = packedFactors.y;
    const float hitKindCode = packedFactors.z;

    const float3 rayDirectionUnit = normalize(
        frameUniforms.cameraForwardAndExposureScale.xyz +
        frameUniforms.cameraRightScaledAndAspectRatio.xyz * input.viewportNormalizedPosition.x +
        frameUniforms.cameraUpScaledAndViewportHeightPixels.xyz * input.viewportNormalizedPosition.y);
    const float3 viewDirectionUnit = -rayDirectionUnit;

    float3 linearRadiance = evaluateStudioBackdropRadiance(rayDirectionUnit);
    if (hitKindCode > 0.25) {
        const float3 hitPointMeters = geometrySample.hitPointAndEyeDistanceMeters.xyz;
        const float eyeDistanceMeters = max(geometrySample.hitPointAndEyeDistanceMeters.w, 1.0e-3);
        const float3 geometricNormalUnit = normalize(geometrySample.geometricNormalAndLightingFactors.xyz);
        const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
        const float pixelConeRadiusMeters =
            max(eyeDistanceMeters * (2.0 * verticalHalfTangent) / float(viewportHeight), 0.0012);

        if (hitKindCode > 0.75) {
            linearRadiance = shadeCatalogPlinthSurface(
                hitPointMeters, geometricNormalUnit, viewDirectionUnit, shadowVisibility, ambientOcclusion,
                pixelConeRadiusMeters);
        } else {
            const float3 radialUpUnit = float3(0.0, 1.0, 0.0);
            const float3 sunDirectionUnit = frameUniforms.sunDirectionAndElevationSine.xyz;
            const float3 directSolarIrradianceOverPi =
                frameUniforms.sunIrradianceOverPiAndWetness.xyz * shadowVisibility;

            SurfaceFlashlightLightSample disabledFlashlight;
            disabledFlashlight.directionToLightUnit = float3(0.0, 1.0, 0.0);
            disabledFlashlight.incidentIrradianceRgb = float3(0.0, 0.0, 0.0);
            disabledFlashlight.valid = 0.0;

            const bool clayGeometryModeEnabled = frameUniforms.groundBounceIrradianceAndClayGeometryMode.w > 0.5;
            if (clayGeometryModeEnabled) {
                float3 unusedAlbedoRgb = float3(0.0, 0.0, 0.0);
                float bakedVolumetricOcclusion = 1.0;
                unpackGamma2AlbedoAndOcclusionUnorm8x4(
                    geometrySample.surfaceSample.word0.y, unusedAlbedoRgb, bakedVolumetricOcclusion);
                const float upwardBlend = 0.5 + 0.5 * dot(geometricNormalUnit, radialUpUnit);
                const float3 skyHemisphereIrradiance = lerp(
                    frameUniforms.skyHorizonIrradianceAndPlinthGridSpacing.xyz,
                    frameUniforms.skyZenithIrradianceAndPlinthRadius.xyz,
                    saturate(dot(geometricNormalUnit, radialUpUnit)));
                const float3 diffuseSkyAndBounceIrradiance = lerp(
                    frameUniforms.groundBounceIrradianceAndClayGeometryMode.xyz, skyHemisphereIrradiance, upwardBlend);
                const float combinedIndirectOcclusion = saturate(min(bakedVolumetricOcclusion, ambientOcclusion));
                linearRadiance = evaluateClayGeometrySolidSurfaceRadiance(
                    geometricNormalUnit, viewDirectionUnit, diffuseSkyAndBounceIrradiance, sunDirectionUnit,
                    directSolarIrradianceOverPi, float3(0.0, 1.0, 0.0), float3(0.0, 0.0, 0.0), disabledFlashlight,
                    combinedIndirectOcclusion);
            } else {
                // Shift triplanar material coordinates away from (0, 0, 0) so centered symmetric specimens (spheres/slabs)
                // never straddle the x == z triplanar mirror plane while keeping 1:1 world-meter PBR tile scaling.
                const float3 materialSampleCoordinatesMeters = hitPointMeters + float3(17.3, 0.0, -11.7);
                ResolvedTerrainMatterInputs terrainInputs = unpackResolvedTerrainMatterInputs(
                    geometrySample.surfaceSample, materialSampleCoordinatesMeters, geometricNormalUnit, radialUpUnit);
                terrainInputs.wetness =
                    max(terrainInputs.wetness, saturate(frameUniforms.sunIrradianceOverPiAndWetness.w));

                const VolumetricMatterShadingResult matterShading = evaluateCachedOrProceduralTerrainMatterShading(
                    terrainInputs, geometrySample.surfaceSample.word1.z, geometricNormalUnit, radialUpUnit,
                    viewDirectionUnit, sunDirectionUnit, eyeDistanceMeters, ambientOcclusion, frameUniforms.surfaceGrid,
                    frameUniforms.weatheringAndHazeParameters);

                const float upwardBlend = 0.5 + 0.5 * dot(matterShading.perturbedNormalUnit, radialUpUnit);
                const float3 skyHemisphereIrradiance = lerp(
                    frameUniforms.skyHorizonIrradianceAndPlinthGridSpacing.xyz,
                    frameUniforms.skyZenithIrradianceAndPlinthRadius.xyz,
                    saturate(dot(matterShading.perturbedNormalUnit, radialUpUnit)));
                const float3 diffuseSkyAndBounceIrradiance = lerp(
                    frameUniforms.groundBounceIrradianceAndClayGeometryMode.xyz, skyHemisphereIrradiance, upwardBlend);

                const float combinedIndirectOcclusion = saturate(
                    matterShading.cavityAmbientOcclusion * min(terrainInputs.bakedVolumetricOcclusion, ambientOcclusion));
                linearRadiance = evaluateDielectricSolidSurfaceRadiance(
                    matterShading.albedoRgb, matterShading.perturbedNormalUnit, geometricNormalUnit, viewDirectionUnit,
                    matterShading.resolvedOpticalChannels, matterShading.unresolvedNormalVariance,
                    matterShading.snowCrystalSparkle, diffuseSkyAndBounceIrradiance, sunDirectionUnit,
                    directSolarIrradianceOverPi, float3(0.0, 1.0, 0.0), float3(0.0, 0.0, 0.0), disabledFlashlight,
                    matterShading.cavityAmbientOcclusion, combinedIndirectOcclusion,
                    matterShading.directHeightMicroShadow, true, matterShading.vegetationVelvetWeight,
                    matterShading.metallic);
            }
        }
    }

    const float3 toneMappedLinear =
        applyAgxToneMapping(linearRadiance, frameUniforms.cameraForwardAndExposureScale.w);
    const float3 displayColor = encodeLinearToDitheredSrgb(toneMappedLinear, input.clipPosition.xy);
    return float4(displayColor, 1.0);
}
