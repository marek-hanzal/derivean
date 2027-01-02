// #730 Analytic Refractive Water Caustics (Jacobian + Chromatic Dispersion) Pass (~0.05-0.08 ms):
// Runs right after DeferredSurfaceShadingAndSkyComposite and BEFORE TranslucentFluidOpaqueCopy so BOTH above-water
// Snell-refracted views AND underwater camera views receive crisp, energy-conserving R/G/B-dispersed caustic webs
// directly on submerged VisBuffer seabeds and riverbeds.
// Multiplicative blend (DST_COLOR * SRC_COLOR) guarantees exact identity on flat/dry/shadowed/murky/abyssal pixels.
// References: Shah, Konttinen & Pattanaik (2007); Daimon & Masumura (2007); Jeschke & Wojtan (2018) (docs/credits.md).
#include "filmic-post-process/FilmicPostProcessCommon.slang"
#include "gpu-fluid/GpuFluidClipmapSampling.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "planet-surface/SurfaceLightingClipmap.slang"
#include "unified-fluid/UnifiedFluidWaveNormalHelpers.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

#ifdef DERIVEAN_DXIL
ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms : register(b0, space3);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b1, space3);
ConstantBuffer<UnifiedFluidSubmergedOpticsUniforms> opticsUniforms : register(b2, space3);
ConstantBuffer<UnifiedFluidSamplingUniforms> fluidSamplingUniforms : register(b3, space3);
ByteAddressBuffer visibilityDepthBuffer : register(t7, space2);
ByteAddressBuffer resolvedSurfaceBuffer : register(t8, space2);
ByteAddressBuffer columnContextClipmap : register(t9, space2);
ByteAddressBuffer sparseSdfGridStateBuffer : register(t10, space2);
#else
[[vk::binding(0, 3)]] ConstantBuffer<PlanetSurfaceUniforms> surfaceUniforms;
[[vk::binding(1, 3)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(2, 3)]] ConstantBuffer<UnifiedFluidSubmergedOpticsUniforms> opticsUniforms;
[[vk::binding(3, 3)]] ConstantBuffer<UnifiedFluidSamplingUniforms> fluidSamplingUniforms;
[[vk::binding(7, 2)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(8, 2)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(9, 2)]] StructuredBuffer<GpuColumnContextCell> columnContextClipmap;
[[vk::binding(10, 2)]] StructuredBuffer<SparseSdfGridUniforms> sparseSdfGridStateBuffer;
#endif

[[vk::binding(3, 2)]] Sampler2D oceanWaveSwellTexture : register(t3, space2) : register(s3, space2);
[[vk::binding(4, 2)]] Sampler2D oceanWaveChopTexture : register(t4, space2) : register(s4, space2);
[[vk::binding(5, 2)]] Sampler2D shorelineWaveletFieldTexture : register(t5, space2) : register(s5, space2);
[[vk::binding(6, 2)]] Sampler2D shallowWaterStateTexture : register(t6, space2) : register(s6, space2);

uint loadCausticsVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

ResolvedSurfaceSample loadCausticsResolvedSurfaceSample(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load<ResolvedSurfaceSample>(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex];
#endif
}

SparseSdfGridUniforms loadCausticsSparseSdfGridUniforms() {
#ifdef DERIVEAN_DXIL
    return sparseSdfGridStateBuffer.Load<SparseSdfGridUniforms>(0u);
#else
    return sparseSdfGridStateBuffer[0u];
#endif
}

[shader("fragment")]
half4 fragmentMain(FullscreenTriangleVertexOutput input) : SV_Target {
    if (opticsUniforms.projectionNearFarAndFlags.w < 0.5 ||
        surfaceUniforms.solarIrradianceAndLightingOptions.x <= 1.0e-4) {
        discard;
    }

    const uint2 pixelCoordinate = uint2(floor(input.clipPosition.xy));
    const uint targetWidthPixels = opticsUniforms.targetAndViewportDimensions.x;
    const uint targetHeightPixels = opticsUniforms.targetAndViewportDimensions.y;
    if (pixelCoordinate.x >= targetWidthPixels || pixelCoordinate.y >= targetHeightPixels) {
        discard;
    }

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x;
    const uint depthBits = loadCausticsVisibilityDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        discard;
    }

    const float nearPlaneMeters = max(opticsUniforms.projectionNearFarAndFlags.x, 0.01);
    const float farPlaneMeters = max(opticsUniforms.projectionNearFarAndFlags.y, nearPlaneMeters + 1.0);
    const float linearDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
    if (!isfinite(linearDepthMeters) || linearDepthMeters > 260.0) {
        discard;
    }

    const float2 viewportCoordinate =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 normalizedDevice = float2(viewportCoordinate.x * 2.0 - 1.0, 1.0 - viewportCoordinate.y * 2.0);
    const float3 eyeRelativeRay = cameraFrame.viewLookAndNearPlaneMeters.xyz +
                                  cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevice.x +
                                  cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevice.y;
    const float3 surfaceOffsetFromEyeMeters = eyeRelativeRay * linearDepthMeters;
    const float3 seabedChartCoordinates =
        reconstructChartCoordinatesFromEyeRelative(surfaceOffsetFromEyeMeters, surfaceUniforms.eyeMetersAndRadius);

    // Query authoritative fluid surface above seabed pixel from ColumnContextClipmap + Layer A shallow water.
    const SparseSdfGridUniforms gridUniforms = loadCausticsSparseSdfGridUniforms();
    const FluidClipmapCellSample fluidCell =
        sampleFluidClipmapCell(gridUniforms, columnContextClipmap, seabedChartCoordinates.xz);
    const float fluidPresence = saturate(fluidCell.fluidChannels.w);
    const bool cellHasTranslucentWater =
        (fluidPresence > 0.02 || ((fluidCell.columnFlags & sparseSdfColumnFlagHasActiveFluidSurface) != 0u)) &&
        ((fluidCell.columnFlags & sparseSdfColumnFlagMoltenPlate) == 0u) &&
        ((fluidCell.columnFlags & sparseSdfColumnFlagConsolidatedSeaIce) == 0u);
    if (!cellHasTranslucentWater) {
        discard;
    }

    float fluidSurfaceElevationMeters = fluidCell.fluidSurfaceElevationMeters;
    float localFlowSpeedMetersPerSecond = max(fluidCell.fluidOpticsAndVelocity.w, 0.0);
    if ((fluidSamplingUniforms.featureFlagsAndParticleCounters.x & unifiedFluidFlagShallowWaterActive) != 0u) {
        float shallowWaterCoverage = 0.0;
        const float4 shallowWaterSample = sampleShallowWaterClipmapAtlas(
            shallowWaterStateTexture, fluidSamplingUniforms, seabedChartCoordinates.xz, shallowWaterCoverage);
        if (shallowWaterCoverage > 0.1 && shallowWaterSample.x > 0.01) {
            localFlowSpeedMetersPerSecond =
                max(localFlowSpeedMetersPerSecond, length(shallowWaterSample.yz) * shallowWaterCoverage);
        }
    }

    const float submergedDepthMeters = fluidSurfaceElevationMeters - seabedChartCoordinates.y;
    if (submergedDepthMeters <= 0.03 || submergedDepthMeters >= 32.0) {
        discard;
    }

    const float3 rawSunDirection = surfaceUniforms.localSunAndCellsPerSide.xyz;
    const float sunDirectionLength = length(rawSunDirection);
    if (sunDirectionLength <= 1.0e-5) {
        discard;
    }
    const float3 sunDirectionUnit = rawSunDirection / sunDirectionLength;
    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float3 surfacePointMeters = surfaceOffsetFromEyeMeters + surfaceUniforms.localObserverAndSolarRadiusRadians.xyz;
    const float3 radialUpUnit = normalize(surfacePointMeters);
    const float sunZenithCosine = dot(sunDirectionUnit, radialUpUnit);
    if (sunZenithCosine <= 0.04) {
        discard;
    }

    const ResolvedSurfaceSample resolvedSample = loadCausticsResolvedSurfaceSample(pixelLinearIndex);
    const float3 seabedNormalUnit = unpackOctahedralNormalSnorm16x2(resolvedSample.word0.x);
    const float seabedFacingSun = saturate(dot(seabedNormalUnit, sunDirectionUnit));
    if (seabedFacingSun <= 0.02) {
        discard;
    }

    // Horizon terrain shadow check so caustics never glow inside shadowed rock overhangs or canyon shadows.
    const float clipmapFade = computeClipmapOuterFadeWeight(surfaceUniforms.surfaceClipmap, seabedChartCoordinates.xz);
    float solarVisibility = smoothstep(0.04, 0.16, sunZenithCosine);
    if (clipmapFade > 0.0) {
        const int baseRing = resolveBaseClipmapRing(surfaceUniforms.surfaceClipmap, seabedChartCoordinates.xz);
        solarVisibility *= evaluateSurfaceHorizonShadow(
            surfaceUniforms.surfaceClipmap, seabedChartCoordinates.xz, seabedChartCoordinates.y, radialUpUnit,
            sunDirectionUnit, planetRadiusMeters, surfaceUniforms.localObserverAndSolarRadiusRadians.w, clipmapFade,
            baseRing, 8, 0.0, surfaceUniforms.maximumPlanetaryReliefMeters);
    }
    if (solarVisibility <= 1.0e-3) {
        discard;
    }

    const float offshoreSignificantHeight =
        max(surfaceUniforms.oceanWaveField.elapsedSecondsWaveHeightIceDampingAndActive.y, 0.05);
    const float localWaveExposure = saturate(fluidCell.fluidWaveAndFlow.x / offshoreSignificantHeight);
    if (localWaveExposure <= 1.0e-4 && localFlowSpeedMetersPerSecond <= 0.05) {
        discard;
    }
    const float iceCoverFraction = fluidPresence > 1.0e-3 ? saturate(fluidCell.fluidChannels.y / fluidPresence) : 0.0;
    const float openLiquidFraction = 1.0 - smoothstep(0.15, 0.75, iceCoverFraction);

    // Turbidity & depth coherence damping: crystal-clear mountain rivers/lagoons stay sharp; turbid/deep beds fade out.
    const float absorptionExcess = max(fluidCell.fluidOpticsAndVelocity.x - 0.34, 0.0);
    const float localTurbidity = saturate(absorptionExcess * 0.45);
    const float depthCoherence =
        smoothstep(0.03, 0.28, submergedDepthMeters) *
        exp(-(0.11 + 1.85 * localTurbidity) * submergedDepthMeters) *
        (1.0 - smoothstep(95.0, 220.0, linearDepthMeters));
    const float causticWeight =
        saturate(depthCoherence * solarVisibility * seabedFacingSun * openLiquidFraction *
                 opticsUniforms.causticOpticsParameters.z);
    if (causticWeight <= 1.0e-3) {
        discard;
    }

    const float3 rawCausticsRgb = evaluateChromaticRefractiveCausticsRgb(
        oceanWaveSwellTexture, oceanWaveChopTexture, shorelineWaveletFieldTexture, surfaceUniforms,
        fluidSamplingUniforms, seabedChartCoordinates.xz, submergedDepthMeters, sunDirectionUnit, radialUpUnit,
        opticsUniforms.causticOpticsParameters.x, opticsUniforms.causticOpticsParameters.y,
        opticsUniforms.causticOpticsParameters.w, localWaveExposure, localFlowSpeedMetersPerSecond);

    // Multiplicative modulation blended continuously around exact 1.0 identity.
    const float3 finalMultiplierRgb = lerp(float3(1.0, 1.0, 1.0), rawCausticsRgb, causticWeight);
    return half4(half3(finalMultiplierRgb), half(1.0h));
}
