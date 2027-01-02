// Pure perceptual Motion- & Fog-Guided Variable Rate Shading (VRS) helpers for 32x32 Deferred Visibility Buffer tile
// classification: foveated center ellipse protection, silhouette/depth/normal/contrast discontinuity detection,
// unjittered camera-motion reprojection velocity, and conservative aerial+valley fog transmittance evaluation.
// References: Yang et al. (2019, PACMCGIT / I3D 2019); Vaidyanathan et al. (2014, HPG 2014) (docs/credits.md).
#pragma once

#include "planet-surface/AtmosphereLookupUniforms.slang"
#include "planet-surface/PlanetSurfaceUniforms.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"

static const uint variableRateFlagEnabled = 1u << 0u;
static const uint variableRateFlagHasValidPreviousCamera = 1u << 1u;
static const uint variableRateFlagAerialLookupActive = 1u << 2u;
static const uint variableRateFlagContactShadowsActive = 1u << 3u;

static const uint variableRateDisallowSilhouetteDepth = 1u << 0u;
static const uint variableRateDisallowNormalEdge = 1u << 1u;
static const uint variableRateDisallowAlbedoContrast = 1u << 2u;
static const uint variableRateDisallowSpecularOrEmissive = 1u << 3u;
static const uint variableRateDisallowNearForeground = 1u << 4u;

static const float variableRateMinimumCoarseDepthMeters = 20.0;
static const float variableRateIntraQuadLogDepthThreshold = 0.075;
static const float variableRateInterQuadLogDepthStepThreshold = 0.14;
static const float variableRateInterQuadSecondDerivativeThreshold = 0.045;
static const float variableRateIntraQuadNormalDotThreshold = 0.955;
static const float variableRateIntraQuadDiagonalNormalDotThreshold = 0.94;
static const float variableRateInterQuadNormalDotThreshold = 0.93;
static const float variableRateAlbedoContrastThreshold = 0.14;
static const float variableRateCurvatureEdgeThreshold = 0.35;
static const float variableRateShadowEdgeContactRangeThreshold = 0.55;

// Conservative closest-point distance test ensuring zero pixels inside the central fovea ellipse ever degrade from 1x1.
bool doesTileTouchFoveaEllipse(uint2 tileOriginLocalPixels, float2 viewportExtentPixels, float2 inverseViewportSize,
                               float foveaNormalizedRadius) {
    const float2 clampedRadius = float2(max(foveaNormalizedRadius, 0.0), max(foveaNormalizedRadius, 0.0));
    if (clampedRadius.x <= 1.0e-4) {
        return false;
    }
    const float2 tileMinimumPixels = float2(tileOriginLocalPixels);
    const float2 tileMaximumPixels = tileMinimumPixels + float2(32.0, 32.0);
    const float2 viewportCenterPixels = viewportExtentPixels * 0.5;
    const float2 closestTilePointPixels = clamp(viewportCenterPixels, tileMinimumPixels, tileMaximumPixels);
    const float2 closestCenteredNormalizedDevice = closestTilePointPixels * inverseViewportSize * 2.0 - float2(1.0, 1.0);
    return dot(closestCenteredNormalizedDevice, closestCenteredNormalizedDevice) < (clampedRadius.x * clampedRadius.x);
}

// Perceptual gamma-2 luminance proxy directly from packed word0.y (zero pow/sqrt cost in tile classifier).
float unpackApproximatePerceptualAlbedoLuminance(uint packedAlbedoAndOcclusionWord) {
    const float redChannel = float(packedAlbedoAndOcclusionWord & 0xFFu) * (1.0 / 255.0);
    const float greenChannel = float((packedAlbedoAndOcclusionWord >> 8u) & 0xFFu) * (1.0 / 255.0);
    const float blueChannel = float((packedAlbedoAndOcclusionWord >> 16u) & 0xFFu) * (1.0 / 255.0);
    return dot(float3(redChannel, greenChannel, blueChannel), float3(0.2126, 0.7152, 0.0722));
}

// Evaluates exact unjittered screen-space motion magnitude [pixels/frame] matching TSR reprojection math (#709).
float evaluatePixelMotionSpeedPixels(float3 surfaceOffsetFromEyeMeters, float2 localPixelCenter,
                                     float2 viewportExtentPixels, float2 inverseViewportSize,
                                     float4x4 previousUnjitteredViewProjection,
                                     float3 cameraDisplacementProjectedMeters,
                                     float2 currentJitterViewportCoordinates) {
    const float2 unjitteredViewportCoordinate =
        localPixelCenter * inverseViewportSize - currentJitterViewportCoordinates;
    const float3 previousEyeRelativeMeters = surfaceOffsetFromEyeMeters + cameraDisplacementProjectedMeters;
    const float4 previousClipPosition = mul(previousUnjitteredViewProjection, float4(previousEyeRelativeMeters, 1.0));
    if (previousClipPosition.w <= 1.0e-5) {
        return 0.0;
    }
    const float2 previousNormalizedDevice = previousClipPosition.xy / previousClipPosition.w;
    const float2 previousViewportCoordinate =
        float2(0.5 * previousNormalizedDevice.x + 0.5, 0.5 - 0.5 * previousNormalizedDevice.y);
    const float2 velocityPixels = (previousViewportCoordinate - unjitteredViewportCoordinate) * viewportExtentPixels;
    if (!isfinite(velocityPixels.x) || !isfinite(velocityPixels.y)) {
        return 0.0;
    }
    return length(velocityPixels);
}

// Conservative lower-bound valley haze optical depth (matching SurfaceValleyHaze.slang at nearest distance & peak height).
float evaluateConservativeValleyHazeOpticalDepth(PlanetSurfaceUniforms surfaceUniforms,
                                                 AtmosphereLookupSamplingUniforms lookupUniforms,
                                                 float minimumEyeDistanceMeters, float maximumSurfaceRadiusMeters) {
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    const float4 valleyHazeParameters = surfaceUniforms.surfaceWeatheringAndValleyHazeParameters;
    const float valleyHazeScaleHeightMeters = valleyHazeParameters.w;
    if (atmospherePressureScale <= 0.0 || valleyHazeScaleHeightMeters <= 1.0 || minimumEyeDistanceMeters <= 35.0) {
        return 0.0;
    }
    const float planetRadiusMeters = max(surfaceUniforms.eyeMetersAndRadius.w, 1.0);
    const float valleyFloorElevationMeters = valleyHazeParameters.z;
    const float inverseScaleHeight = 1.0 / max(valleyHazeScaleHeightMeters, 1.0);
    const float surfaceElevationMeters = maximumSurfaceRadiusMeters - planetRadiusMeters;
    const float surfaceHeightAboveFloorMeters = max(surfaceElevationMeters - valleyFloorElevationMeters, 0.0);
    const float normalizedSurfaceHeight = min(surfaceHeightAboveFloorMeters * inverseScaleHeight, 32.0);
    const float normalizedEyeHeight = surfaceUniforms.flashlightConeAndReferenceDistance.w;
    const float observerVerticalDensity = lookupUniforms.normalizedAfterglowAndReserved.w;
    const float heightDifference = normalizedEyeHeight - normalizedSurfaceHeight;
    const float meanVerticalDensity = clamp(
        abs(heightDifference) > 1.0e-3
            ? ((exp(-normalizedSurfaceHeight) - observerVerticalDensity) / heightDifference)
            : exp(-0.5 * (normalizedEyeHeight + normalizedSurfaceHeight)),
        0.0, 1.0);
    if (meanVerticalDensity <= 1.0e-4) {
        return 0.0;
    }
    const float atmosphericPresence = smoothstep(0.0, 0.35, atmospherePressureScale);
    const float nearFieldFadeIn = smoothstep(35.0, 190.0, minimumEyeDistanceMeters);
    const float climaticLoading = max(saturate(valleyHazeParameters.x), saturate(valleyHazeParameters.y));
    const float baseExtinctionPerMeter = lerp(1.55e-4, 2.55e-4, climaticLoading) * atmosphericPresence;
    return min(baseExtinctionPerMeter * minimumEyeDistanceMeters * meanVerticalDensity * nearFieldFadeIn, 0.50);
}

// Evaluates conservative maximum-channel transmittance across the 4 inner corners of a 32x32 tile at minimum distance,
// reusing the canonical froxel + C^1 horizon-tail sampler from AtmosphereLookupUniforms.slang.
float evaluateConservativeTileFogTransmittance(Sampler3D<half4> aerialOpticalDepthTexture,
                                               AtmosphereLookupSamplingUniforms lookupUniforms,
                                               PlanetSurfaceUniforms surfaceUniforms,
                                               float2 tileOriginTargetPixels, float minimumEyeDistanceMeters,
                                               float maximumSurfaceRadiusMeters) {
    const float atmospherePressureScale = surfaceUniforms.solarIrradianceAndLightingOptions.z;
    if (atmospherePressureScale <= 0.0 || lookupUniforms.aerialRangeAndLookupFlags.z <= 0.5 ||
        minimumEyeDistanceMeters <= 1.0e-3) {
        return 1.0;
    }
    float3 transmittanceBottomLeft;
    float3 transmittanceBottomRight;
    float3 transmittanceTopLeft;
    float3 transmittanceTopRight;
    float3 unusedInscatter;
    sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
        aerialOpticalDepthTexture, aerialOpticalDepthTexture, lookupUniforms,
        tileOriginTargetPixels + float2(4.0, 4.0), minimumEyeDistanceMeters, transmittanceBottomLeft, unusedInscatter);
    sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
        aerialOpticalDepthTexture, aerialOpticalDepthTexture, lookupUniforms,
        tileOriginTargetPixels + float2(28.0, 4.0), minimumEyeDistanceMeters, transmittanceBottomRight,
        unusedInscatter);
    sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
        aerialOpticalDepthTexture, aerialOpticalDepthTexture, lookupUniforms,
        tileOriginTargetPixels + float2(4.0, 28.0), minimumEyeDistanceMeters, transmittanceTopLeft, unusedInscatter);
    sampleAerialPerspectiveFroxelVolumeWithHorizonTail(
        aerialOpticalDepthTexture, aerialOpticalDepthTexture, lookupUniforms,
        tileOriginTargetPixels + float2(28.0, 28.0), minimumEyeDistanceMeters, transmittanceTopRight, unusedInscatter);
    const float3 maximumFroxelTransmittance =
        max(max(transmittanceBottomLeft, transmittanceBottomRight), max(transmittanceTopLeft, transmittanceTopRight));
    const float valleyOpticalDepth = evaluateConservativeValleyHazeOpticalDepth(
        surfaceUniforms, lookupUniforms, minimumEyeDistanceMeters, maximumSurfaceRadiusMeters);
    const float3 totalTransmittance = maximumFroxelTransmittance * exp(-valleyOpticalDepth);
    return max(totalTransmittance.x, max(totalTransmittance.y, totalTransmittance.z));
}

uint evaluatePixelVariableRateDisallowFlags(ResolvedSurfaceSample sample, float linearViewDepthMeters) {
    uint disallowFlags = 0u;
    if (linearViewDepthMeters < variableRateMinimumCoarseDepthMeters) {
        disallowFlags |= variableRateDisallowNearForeground;
    }
    const uint quantizedRoughness = sample.word0.z & 0xFFu;
    const uint quantizedWetness = (sample.word0.z >> 8u) & 0xFFu;
    const uint quantizedWaterContact = (sample.word0.z >> 24u) & 0xFFu;
    // Glossy specular highlights (roughness < 0.35), wet sheen on smooth surfaces, or shoreline puddles stay 1x1,
    // while matte humid soil/foliage (roughness >= 0.65) remains eligible for coarse VRS under motion or dense fog.
    if (quantizedRoughness < 90u || (quantizedWetness > 140u && quantizedRoughness < 165u) ||
        quantizedWaterContact > 128u) {
        disallowFlags |= variableRateDisallowSpecularOrEmissive;
    }
    const float analyticalScaledCurvature = unpackHalf2Words(sample.word1.y).y;
    if (abs(analyticalScaledCurvature) > variableRateCurvatureEdgeThreshold) {
        disallowFlags |= variableRateDisallowNormalEdge;
    }
    return disallowFlags;
}

uint evaluateQuadNeighborPairDiscontinuity(float referenceLogDepth, float neighborLogDepth, float3 referenceNormalUnit,
                                           float3 neighborNormalUnit, float referenceLuminance, float neighborLuminance,
                                           float logDepthThreshold, float normalDotThreshold) {
    uint disallowFlags = 0u;
    if (abs(neighborLogDepth - referenceLogDepth) > logDepthThreshold) {
        disallowFlags |= variableRateDisallowSilhouetteDepth;
    }
    if (dot(referenceNormalUnit, neighborNormalUnit) < normalDotThreshold) {
        disallowFlags |= variableRateDisallowNormalEdge;
    }
    if (abs(neighborLuminance - referenceLuminance) > variableRateAlbedoContrastThreshold) {
        disallowFlags |= variableRateDisallowAlbedoContrast;
    }
    return disallowFlags;
}
