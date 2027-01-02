// Layer C Pass 4 Fragment Shader: Reconstructs smooth world-space normals from Truong & Yuksel (2018) narrow-range
// filtered particle depth via minimum-difference derivatives and shades seamlessly with unified SurfaceWaterOptics,
// Snell refraction, Beer-Lambert spectral absorption, vorticity whitewater foam, and Planck blackbody thermal emission.
// References: Truong & Yuksel (2018); Pope & Fry (1997); Koepke (1984); Planck (1901) (docs/credits.md).
#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceEmissionRadiance.slang"
#include "planet-surface/SurfaceShadingEpilogue.slang"
#include "unified-fluid/UnifiedFluidSharedTypes.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/SurfaceWaterOptics.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b0, space3);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space3);
ConstantBuffer<UnifiedFluidNarrowRangeUniforms> narrowRangeUniforms : register(b2, space3);
#else
[[vk::binding(0, 3)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(1, 3)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(2, 3)]] ConstantBuffer<UnifiedFluidNarrowRangeUniforms> narrowRangeUniforms;
#endif

[[vk::binding(0, 2)]] Sampler2D filteredLinearDepthTexture : register(t0, space2) : register(s0, space2);
[[vk::binding(1, 2)]] Sampler2D<half4> particleMaterialTexture : register(t1, space2) : register(s1, space2);
[[vk::binding(2, 2)]] Sampler2D<half> particleThicknessTexture : register(t2, space2) : register(s2, space2);
[[vk::binding(3, 2)]] Sampler2D opaqueSceneColorTexture : register(t3, space2) : register(s3, space2);

float3 reconstructEyeRelativePositionAtPixel(float2 pixelCenter, float linearDepthMeters) {
    const float2 viewportCoordinate =
        (pixelCenter - cameraFrame.viewportOriginAndInverseSize.xy) * cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 normalizedDevice = float2(viewportCoordinate.x * 2.0 - 1.0, 1.0 - viewportCoordinate.y * 2.0);
    const float3 rayDirection = cameraFrame.viewLookAndNearPlaneMeters.xyz +
                                cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevice.x +
                                cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevice.y;
    return rayDirection * linearDepthMeters;
}

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float2 pixelCenter = floor(input.clipPosition.xy) + float2(0.5, 0.5);
    const float2 inverseTargetSize = narrowRangeUniforms.viewportOriginAndInverseTargetSize.zw;
    const float2 sampleCoordinate = pixelCenter * inverseTargetSize;
    const float centerDepthMeters = filteredLinearDepthTexture.SampleLevel(sampleCoordinate, 0.0).r;
    if (centerDepthMeters <= 1.0e-4 || !isfinite(centerDepthMeters)) {
        discard;
    }

    // One-sided minimum-difference finite derivatives prevent silhouette normal flipping along fluid edges.
    const float depthRight =
        filteredLinearDepthTexture.SampleLevel(sampleCoordinate + float2(inverseTargetSize.x, 0.0), 0.0).r;
    const float depthLeft =
        filteredLinearDepthTexture.SampleLevel(sampleCoordinate - float2(inverseTargetSize.x, 0.0), 0.0).r;
    const float depthDown =
        filteredLinearDepthTexture.SampleLevel(sampleCoordinate + float2(0.0, inverseTargetSize.y), 0.0).r;
    const float depthUp =
        filteredLinearDepthTexture.SampleLevel(sampleCoordinate - float2(0.0, inverseTargetSize.y), 0.0).r;

    const float3 centerEyeRelative = reconstructEyeRelativePositionAtPixel(pixelCenter, centerDepthMeters);
    float3 derivativeEast = float3(1.0, 0.0, 0.0);
    const bool rightValid = depthRight > 1.0e-4;
    const bool leftValid = depthLeft > 1.0e-4;
    if (rightValid && (!leftValid || abs(depthRight - centerDepthMeters) <= abs(centerDepthMeters - depthLeft))) {
        derivativeEast = reconstructEyeRelativePositionAtPixel(pixelCenter + float2(1.0, 0.0), depthRight) - centerEyeRelative;
    } else if (leftValid) {
        derivativeEast = centerEyeRelative - reconstructEyeRelativePositionAtPixel(pixelCenter - float2(1.0, 0.0), depthLeft);
    }

    float3 derivativeSouth = float3(0.0, -1.0, 0.0);
    const bool downValid = depthDown > 1.0e-4;
    const bool upValid = depthUp > 1.0e-4;
    if (downValid && (!upValid || abs(depthDown - centerDepthMeters) <= abs(centerDepthMeters - depthUp))) {
        derivativeSouth = reconstructEyeRelativePositionAtPixel(pixelCenter + float2(0.0, 1.0), depthDown) - centerEyeRelative;
    } else if (upValid) {
        derivativeSouth = centerEyeRelative - reconstructEyeRelativePositionAtPixel(pixelCenter - float2(0.0, 1.0), depthUp);
    }

    const float3 viewDirectionUnit = normalize(-centerEyeRelative);
    float3 surfaceNormalUnit = cross(derivativeSouth, derivativeEast);
    const float normalLength = length(surfaceNormalUnit);
    surfaceNormalUnit = normalLength > 1.0e-6 ? (surfaceNormalUnit / normalLength) : viewDirectionUnit;
    if (dot(surfaceNormalUnit, viewDirectionUnit) < 0.0) {
        surfaceNormalUnit = -surfaceNormalUnit;
    }

    const float rawThicknessMeters = float(particleThicknessTexture.SampleLevel(sampleCoordinate, 0.0));
    if (rawThicknessMeters <= 1.0e-4) {
        discard;
    }
    const float4 materialSample = float4(particleMaterialTexture.SampleLevel(sampleCoordinate, 0.0));
    const float thicknessMeters = max(rawThicknessMeters, 0.04);
    const float temperatureKelvin = max(materialSample.x * 1000.0, 180.0);
    const float turbidityFraction = saturate(materialSample.y);
    const float vorticityFoamFraction = saturate(materialSample.z);
    const float opacityFraction = saturate(materialSample.w);

    const float3 rawSunDirection = surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float sunDirectionLength = length(rawSunDirection);
    const float3 sunDirectionUnit =
        sunDirectionLength > 1.0e-5 ? (rawSunDirection / sunDirectionLength) : float3(0.0, 1.0, 0.0);
    const float solarScale = max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0);
    const float3 directSolarIrradianceOverPi = float3(1.0, 0.96, 0.90) * (referenceSolarIrradianceOverPi * solarScale);
    const float3 diffuseSkyIrradiance = float3(0.18, 0.24, 0.34) * max(solarScale, 0.12);

    // Data-driven optical parameters derived continuously from turbidity & opacity (zero hardcoded material branches).
    const float effectiveRoughness = lerp(0.06, 0.32, saturate(opacityFraction * 0.75 + vorticityFoamFraction * 0.45));
    const float fresnelReflectance = evaluateWaterRoughFresnelReflectance(
        dot(surfaceNormalUnit, viewDirectionUnit), effectiveRoughness, lerp(0.02037, 0.044, opacityFraction));
    const float glintFactor = evaluateWaterMicrofacetGlintFactor(
        surfaceNormalUnit, viewDirectionUnit, sunDirectionUnit, effectiveRoughness, lerp(0.02037, 0.044, opacityFraction));
    const float3 directSpecularRadiance = directSolarIrradianceOverPi * (atmosphericPi * glintFactor);

    const float3 absorptionPerMeter =
        lerp(float3(0.340, 0.0434, 0.00635), float3(3.8, 3.2, 2.8), saturate(turbidityFraction + opacityFraction * 0.85));
    const float3 transmittanceRgb = exp(-absorptionPerMeter * min(thicknessMeters * 1.4, 24.0));

    // Subtle refracted background scene sample for clear translucent waterfalls & jets.
    const float2 refractionOffset = clamp(surfaceNormalUnit.xz * (0.015 * min(thicknessMeters, 2.0)),
                                          float2(-0.04, -0.04), float2(0.04, 0.04));
    const float2 refractedCoordinate = saturate(sampleCoordinate + refractionOffset);
    const float3 backgroundSceneRadiance =
        narrowRangeUniforms.projectionNearFarAndFlags.w > 0.5
            ? float3(sanitizeHalfRadiance3(half3(opaqueSceneColorTexture.SampleLevel(refractedCoordinate, 0.0).rgb)))
            : float3(0.04, 0.06, 0.08);
    const float3 volumeScatterAlbedo = lerp(float3(0.04, 0.18, 0.24), float3(0.18, 0.14, 0.11),
                                            saturate(turbidityFraction + opacityFraction));
    const float3 volumeScatterRadiance =
        volumeScatterAlbedo * (diffuseSkyIrradiance + directSolarIrradianceOverPi * saturate(dot(surfaceNormalUnit, sunDirectionUnit)));
    const float3 skyReflectionRadiance =
        diffuseSkyIrradiance * (1.25 + 0.65 * saturate(surfaceNormalUnit.y));

    const float3 refractedBodyRadiance =
        lerp(backgroundSceneRadiance * transmittanceRgb + (float3(1.0, 1.0, 1.0) - transmittanceRgb) * volumeScatterRadiance,
             volumeScatterRadiance, opacityFraction);
    float3 fluidRadiance = (1.0 - fresnelReflectance) * refractedBodyRadiance +
                           fresnelReflectance * skyReflectionRadiance + directSpecularRadiance;

    // Aerated whitewater foam from vorticity/turbulence (attenuated automatically for opaque viscous fluids).
    const float foamCoverage = saturate(vorticityFoamFraction * (1.0 - opacityFraction * 0.85) * 0.82);
    if (foamCoverage > 1.0e-3) {
        const float3 foamRadiance = float3(0.56, 0.60, 0.63) *
                                    (diffuseSkyIrradiance + directSolarIrradianceOverPi * saturate(dot(surfaceNormalUnit, sunDirectionUnit)));
        fluidRadiance = lerp(fluidRadiance, foamRadiance, foamCoverage);
    }

    // Continuous Planck blackbody emission for incandescent high-temperature fluid particles (zero material branch).
    if (temperatureKelvin > 520.0) {
        fluidRadiance += resolveSurfaceEmissionRadiance(temperatureKelvin, surfaceUniforms.ambientMoltenSkinParameters);
    }

    const float surfaceCoverageAlpha = saturate(smoothstep(0.02, 0.16, thicknessMeters) * (0.72 + 0.28 * opacityFraction));
    const half3 safeRadianceHalf = clampLinearRadianceToSafeHalf3(fluidRadiance);
    return half4(resolveSurfaceDisplayOutput(float3(safeRadianceHalf), surfaceCoverageAlpha,
                                             surfaceUniforms.cameraExposureScale,
                                             narrowRangeUniforms.projectionNearFarAndFlags.z > 0.5, input.clipPosition.xy));
}
