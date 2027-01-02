// #730 Underwater Volumetric God-Rays & Volume Backscatter Pass (runs strictly when camera is submerged below fluid):
// 16-step blue-noise-jittered volumetric raymarch along the underwater view ray evaluating overhead wave-surface
// Jacobian light-shaft convergence, Henyey-Greenstein aquatic forward scattering (g = 0.72), SurfaceLightingClipmap
// terrain shadows, and 2-way Beer-Lambert spectral attenuation. Additive composite (ONE + ONE).
// References: Mobley (1994); Henyey & Greenstein (1941); Gordon et al. (1988); Shah et al. (2007) (docs/credits.md).
#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "unified-fluid/UnifiedFluidWaveNormalHelpers.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/AtmosphericScatteringCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b0, space3);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space3);
ConstantBuffer<UnifiedFluidSubmergedOpticsUniforms> opticsUniforms : register(b2, space3);
ConstantBuffer<UnifiedFluidSamplingUniforms> fluidSamplingUniforms : register(b3, space3);
ByteAddressBuffer visibilityDepthBuffer : register(t6, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(1, 3)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(2, 3)]] ConstantBuffer<UnifiedFluidSubmergedOpticsUniforms> opticsUniforms;
[[vk::binding(3, 3)]] ConstantBuffer<UnifiedFluidSamplingUniforms> fluidSamplingUniforms;
[[vk::binding(6, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
#endif

[[vk::binding(3, 2)]] Sampler2D oceanWaveSwellTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D oceanWaveChopTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D shorelineWaveletFieldTexture : register(t5, space2) : register(s5, space2);

uint loadUnderwaterRayVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

float evaluateInterleavedGradientNoise(float2 pixelCoordinate) {
    return frac(52.9829189 * frac(dot(pixelCoordinate, float2(0.06711056, 0.00583715))));
}

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    const float submersionDepthMeters = opticsUniforms.underwaterMediumParameters.y;
    const float solarScale = max(surfaceUniforms.solarIrradianceAndLightingOptions.x, 0.0);
    if (submersionDepthMeters <= 1.0e-4 || solarScale <= 1.0e-4) {
        return half4(0.0h, 0.0h, 0.0h, 0.0h);
    }

    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    const uint targetWidthPixels = opticsUniforms.targetAndViewportDimensions.x;
    const uint targetHeightPixels = opticsUniforms.targetAndViewportDimensions.y;
    if (pixelCoordinate.x >= targetWidthPixels || pixelCoordinate.y >= targetHeightPixels) {
        return half4(0.0h, 0.0h, 0.0h, 0.0h);
    }

    const uint depthBits =
        loadUnderwaterRayVisibilityDepthBits(pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x);
    float3 viewRayUnit = float3(0.0, 0.0, 1.0);
    float maximumMarchMeters = 0.0;
    reconstructSubmergedViewRayAndPathMeters(pixelCoordinate, cameraFrame, opticsUniforms, depthBits, 42.0, 42.0,
                                             viewRayUnit, maximumMarchMeters);
    if (maximumMarchMeters <= 0.15) {
        return half4(0.0h, 0.0h, 0.0h, 0.0h);
    }

    const float3 rawSunDirection = surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float sunLength = length(rawSunDirection);
    const float3 sunDirectionUnit = sunLength > 1.0e-5 ? (rawSunDirection / sunLength) : float3(0.0, 1.0, 0.0);
    const float refractiveIndex = max(opticsUniforms.causticOpticsParameters.x, 1.01);
    const float3 refractedDownwardLight = refract(-sunDirectionUnit, float3(0.0, 1.0, 0.0), 1.0 / refractiveIndex);
    const float3 refractedSunUpUnit =
        dot(refractedDownwardLight, refractedDownwardLight) > 1.0e-6 ? normalize(-refractedDownwardLight)
                                                                     : float3(0.0, 1.0, 0.0);
    const float refractedDownwardCosine = max(refractedSunUpUnit.y, 0.25);

    const float scatterCosine = clamp(dot(viewRayUnit, refractedSunUpUnit), -1.0, 1.0);
    const float forwardAsymmetry = clamp(opticsUniforms.underwaterMediumParameters.w, 0.2, 0.88);
    const float aquaticPhaseFunction =
        0.72 * min(evaluateHenyeyGreensteinPhase(scatterCosine, forwardAsymmetry), 3.6) +
        0.28 * evaluateHenyeyGreensteinPhase(scatterCosine, 0.22);

    const float turbidityFraction = saturate(opticsUniforms.underwaterMediumParameters.z);
    const float3 baseAbsorptionPerMeter =
        max(opticsUniforms.underwaterAbsorptionAndBackscatter.xyz, float3(1.0e-4, 1.0e-4, 1.0e-4));
    const float3 effectiveExtinctionPerMeter =
        baseAbsorptionPerMeter * (1.0 + 1.65 * turbidityFraction) + float3(0.06, 0.055, 0.045) * turbidityFraction;
    const float volumeScatterCoefficient =
        max(opticsUniforms.underwaterAbsorptionAndBackscatter.w, 0.002) + 0.055 * turbidityFraction;
    const float surfaceElevationMeters = opticsUniforms.underwaterMediumParameters.x;
    const float sunZenithFactor = smoothstep(0.02, 0.22, sunDirectionUnit.y);
    const float3 surfaceEnteredIrradianceRgb =
        float3(1.0, 0.96, 0.90) * (referenceSolarIrradianceOverPi * solarScale * sunZenithFactor);
    const float3 ambientUnderwaterIrradianceRgb =
        float3(0.045, 0.11, 0.16) * max(solarScale * sunZenithFactor, 0.05);

    const uint stepCount = 16u;
    const float stepLengthMeters = maximumMarchMeters / float(stepCount);
    const float ditherFraction = evaluateInterleavedGradientNoise(float2(pixelCoordinate));
    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);

    float3 accumulatedInscatterRgb = float3(0.0, 0.0, 0.0);
    [loop]
    for (uint stepIndex = 0u; stepIndex < stepCount; ++stepIndex) {
        const float sampleDistanceMeters = (float(stepIndex) + ditherFraction) * stepLengthMeters;
        const float3 sampleEyeOffsetMeters = viewRayUnit * sampleDistanceMeters;
        const float3 sampleChartCoordinates =
            reconstructChartCoordinatesFromEyeRelative(sampleEyeOffsetMeters, surfaceUniforms.eyeMetersAndRadius);
        const float sampleSubmersionMeters = max(surfaceElevationMeters - sampleChartCoordinates.y, 0.05);

        // Project upward along refracted sun vector to sample live surface wave Jacobian shaft convergence.
        const float2 surfaceInterceptChart =
            sampleChartCoordinates.xz + (sampleSubmersionMeters / refractedDownwardCosine) * refractedSunUpUnit.xz;
        const float activeWaveExposure =
            surfaceUniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y > 1.0e-4 ? 1.0 : 0.0;
        const float shaftFocus = evaluateSingleChannelJacobianCausticMultiplier(
            oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms,
            fluidSamplingUniforms, surfaceInterceptChart, sampleSubmersionMeters, refractedDownwardCosine,
            refractiveIndex, opticsUniforms.causticOpticsParameters.w, activeWaveExposure, 0.0);

        float terrainShadowVisibility = 1.0;
        const float clipmapFade =
            computeClipmapOuterFadeWeight(surfaceUniforms.surfaceClipmap, sampleChartCoordinates.xz);
        if (clipmapFade > 0.0 && sunZenithFactor > 1.0e-3) {
            const int baseRing = resolveBaseClipmapRing(surfaceUniforms.surfaceClipmap, sampleChartCoordinates.xz);
            terrainShadowVisibility = evaluateSurfaceHorizonShadow(
                surfaceUniforms.surfaceClipmap, sampleChartCoordinates.xz, sampleChartCoordinates.y,
                float3(0.0, 1.0, 0.0), sunDirectionUnit, planetRadiusMeters,
                surfaceUniforms.localObserverAndSolarRadiusRadians.w, clipmapFade, baseRing, 6, 0.0,
                surfaceUniforms.maximumPlanetaryReliefMeters);
        }

        const float downwardPathMeters = sampleSubmersionMeters / refractedDownwardCosine;
        const float3 twoWayTransmittance =
            exp(-effectiveExtinctionPerMeter * (downwardPathMeters + sampleDistanceMeters));
        const float3 shaftScatterRgb =
            (surfaceEnteredIrradianceRgb * (shaftFocus * terrainShadowVisibility * aquaticPhaseFunction) +
             ambientUnderwaterIrradianceRgb) *
            (volumeScatterCoefficient * stepLengthMeters);
        accumulatedInscatterRgb += shaftScatterRgb * twoWayTransmittance;
    }

    const float exposureScale = surfaceUniforms.cameraExposureScale > 0.0 ? surfaceUniforms.cameraExposureScale : 0.94;
    const float displayGain = (opticsUniforms.projectionNearFarAndFlags.z > 0.5) ? exposureScale : (exposureScale * 0.45);
    const half3 safeRadianceHalf = clampLinearRadianceToSafeHalf3(accumulatedInscatterRgb * displayGain);
    return half4(safeRadianceHalf, half(0.0h));
}
