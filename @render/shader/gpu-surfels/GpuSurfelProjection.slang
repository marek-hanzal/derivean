// Cohesive analytical 3D oriented ellipsoid geometry, wind-shadowed sway (#708), orthonormal tangent frames,
// screen-space projection, and reversed-Z depth conversion shared bit-for-bit across cull, Subpass 1, Subpass 2,
// 16x16 tiles, and resolve (268 lines).
// References: Zwicker et al. (2001); Evans (2015) (docs/credits.md).
#pragma once

#include "gpu-surfels/GpuSurfelShared.slang"
#include "world/OctahedralNormalEncoding.slang"

float3 computeSurfelEllipsoidSemiAxesMeters(UnpackedGpuSurfel surfel) {
    const float baseRadius = surfel.radiusMeters;
    const float heightAxis = baseRadius * surfel.aspectRatio;
    if (surfel.shapeProfileCode == gpuSurfelShapeProfileFoliageTuft) {
        return float3(baseRadius * 0.62, heightAxis, baseRadius * 0.28);
    }
    if (surfel.shapeProfileCode == gpuSurfelShapeProfileGranularClast) {
        return float3(baseRadius * 1.12, heightAxis, baseRadius * 0.80);
    }
    if (surfel.shapeProfileCode == gpuSurfelShapeProfileSurfaceMat) {
        return float3(baseRadius * 1.24, heightAxis, baseRadius * 0.94);
    }
    return float3(baseRadius * 1.16, heightAxis, baseRadius * 0.94);
}

float3 evaluateSurfelWindDisplacementChartMeters(UnpackedGpuSurfel surfel, float4 localWindAndShelterParameters,
                                                 float elapsedSeconds) {
    if (!surfel.organicFoliage || elapsedSeconds <= 1.0e-5 || surfel.complianceOrWetness <= 1.0e-3) {
        return float3(0.0, 0.0, 0.0);
    }
    const float upwindExposureFraction = saturate(localWindAndShelterParameters.z);
    if (upwindExposureFraction <= 1.0e-3) {
        return float3(0.0, 0.0, 0.0);
    }
    const float2 shelteredWindHorizontal = localWindAndShelterParameters.xy;
    const float shelteredWindSpeedMetersPerSecond = length(shelteredWindHorizontal);
    if (shelteredWindSpeedMetersPerSecond <= 0.05) {
        return float3(0.0, 0.0, 0.0);
    }
    const float2 windDirectionUnit = shelteredWindHorizontal / shelteredWindSpeedMetersPerSecond;
    const float2 crossWindDirectionUnit = float2(-windDirectionUnit.y, windDirectionUnit.x);
    const float windIntensity = saturate(shelteredWindSpeedMetersPerSecond / 14.0) * upwindExposureFraction;

    const float alongWindCoordinate = dot(surfel.chartPositionMeters.xz, windDirectionUnit);
    const float crossWindCoordinate = dot(surfel.chartPositionMeters.xz, crossWindDirectionUnit);
    // Keep angular sway frequencies constant so time-varying sheltered wind speed never multiplies cumulative
    // elapsedSeconds (preventing t * d(omega)/dt phase strobing when walking across overhangs or windbreaks).
    const float wrappedElapsedSeconds = fmod(elapsedSeconds, 628.31853);
    const float primaryGustAngularSpeed = 2.65;
    const float secondaryGustAngularSpeed = 3.76;
    const float phasePrimary =
        alongWindCoordinate * 0.44 + crossWindCoordinate * 0.16 - wrappedElapsedSeconds * primaryGustAngularSpeed;
    const float phaseSecondary =
        alongWindCoordinate * -0.21 + crossWindCoordinate * 0.53 - wrappedElapsedSeconds * secondaryGustAngularSpeed;
    const float gustEnvelope = 0.55 + 0.45 * sin(phaseSecondary * 0.45);
    const float maximumAmplitudeMeters =
        min(surfel.radiusMeters * surfel.aspectRatio * 0.24 * surfel.complianceOrWetness, 0.055);
    const float bendAmplitudeMeters = maximumAmplitudeMeters * windIntensity * gustEnvelope;
    const float2 displacementHorizontal =
        windDirectionUnit * ((0.42 + 0.58 * sin(phasePrimary)) * bendAmplitudeMeters) +
        crossWindDirectionUnit * (cos(phaseSecondary) * bendAmplitudeMeters * 0.34);
    return float3(displacementHorizontal.x, 0.0, displacementHorizontal.y);
}

void buildSurfelWorldOrthonormalBasis(float3 chartNormalUnit, float3 outwardUnit, float azimuthRadians,
                                      out float3 tangentUnitOut, out float3 normalUnitOut,
                                      out float3 bitangentUnitOut) {
    float3 eastTangentUnit;
    float3 southTangentUnit;
    buildSafeChartCurvedTangentBasis(outwardUnit, eastTangentUnit, southTangentUnit);
    normalUnitOut = normalize(
        chartNormalUnit.x * eastTangentUnit + chartNormalUnit.y * outwardUnit + chartNormalUnit.z * southTangentUnit);
    const float3 referenceVector = abs(normalUnitOut.y) < 0.92 ? float3(0.0, 1.0, 0.0) : float3(1.0, 0.0, 0.0);
    const float3 baseTangent = normalize(cross(referenceVector, normalUnitOut));
    const float3 baseBitangent = cross(normalUnitOut, baseTangent);
    float sineAngle;
    float cosineAngle;
    sincos(azimuthRadians, sineAngle, cosineAngle);
    tangentUnitOut = baseTangent * cosineAngle + baseBitangent * sineAngle;
    bitangentUnitOut = -baseTangent * sineAngle + baseBitangent * cosineAngle;
}

float computeMaximumAllowedSurfelDiameterPixels(VisibilityCameraFrameUniforms cameraFrame) {
    return max(192.0,
               0.35 * float(max(cameraFrame.viewportExtentAndReserved.x, cameraFrame.viewportExtentAndReserved.y)));
}

float convertLinearViewDepthToReversedZ(float linearViewDepthMeters, float nearPlaneMeters, float farPlaneMeters) {
    const float denominator = max(linearViewDepthMeters * (farPlaneMeters - nearPlaneMeters), 1.0e-7);
    return (nearPlaneMeters * (farPlaneMeters - linearViewDepthMeters)) / denominator;
}

// Analytical 3D ray-ellipsoid intersection along centerRay (dot(centerRay, viewLook) == 1 -> t == linearViewDepth).
bool intersectOrientedSurfelEllipsoid(float3 centerEyeRelativeMeters, float3 tangentUnit, float3 normalUnit,
                                      float3 bitangentUnit, float3 inverseSemiAxesPerMeter, float3 centerRay,
                                      float nearPlaneMeters, out float hitLinearDepthMetersOut,
                                      out float3 localHitUnitOut) {
    hitLinearDepthMetersOut = 0.0;
    localHitUnitOut = float3(0.0, 1.0, 0.0);
    const float3 localOriginScaled = float3(
        dot(-centerEyeRelativeMeters, tangentUnit), dot(-centerEyeRelativeMeters, normalUnit),
        dot(-centerEyeRelativeMeters, bitangentUnit)) * inverseSemiAxesPerMeter;
    const float3 localDirectionScaled = float3(
        dot(centerRay, tangentUnit), dot(centerRay, normalUnit), dot(centerRay, bitangentUnit)) *
        inverseSemiAxesPerMeter;
    const float quadraticA = dot(localDirectionScaled, localDirectionScaled);
    const float quadraticB = dot(localOriginScaled, localDirectionScaled);
    const float quadraticC = dot(localOriginScaled, localOriginScaled) - 1.0;
    const float discriminant = quadraticB * quadraticB - quadraticA * quadraticC;
    if (discriminant < 0.0 || quadraticA <= 1.0e-8) {
        return false;
    }
    const float root = sqrt(discriminant);
    const float hitDepth = (-quadraticB - root) / quadraticA;
    if (hitDepth <= nearPlaneMeters) {
        return false;
    }
    hitLinearDepthMetersOut = hitDepth;
    localHitUnitOut = localOriginScaled + localDirectionScaled * hitDepth;
    return true;
}

struct EvaluatedSurfelProjection {
    bool visible;
    float3 centerEyeRelativeMeters;
    float3 tangentUnit;
    float3 normalUnit;
    float3 bitangentUnit;
    float3 effectiveSemiAxesMeters;
    float linearCenterDepthMeters;
    float projectedDiameterPixels;
    float2 screenCenterPixel;
    float2 screenHalfExtentPixels;
};

EvaluatedSurfelProjection evaluateSurfelScreenProjection(UnpackedGpuSurfel surfel, PlanetSurfaceUniforms surfaceUniforms,
                                                         VisibilityCameraFrameUniforms cameraFrame,
                                                         float elapsedSeconds, bool enforceMinimumSmallRadius) {
    EvaluatedSurfelProjection result;
    result.visible = false;
    result.centerEyeRelativeMeters = float3(0.0, 0.0, 0.0);
    result.tangentUnit = float3(1.0, 0.0, 0.0);
    result.normalUnit = float3(0.0, 1.0, 0.0);
    result.bitangentUnit = float3(0.0, 0.0, 1.0);
    result.effectiveSemiAxesMeters = float3(0.05, 0.05, 0.05);
    result.linearCenterDepthMeters = 0.0;
    result.projectedDiameterPixels = 0.0;
    result.screenCenterPixel = float2(0.0, 0.0);
    result.screenHalfExtentPixels = float2(0.0, 0.0);

    const float3 displacedChartMeters =
        surfel.chartPositionMeters +
        evaluateSurfelWindDisplacementChartMeters(surfel, surfaceUniforms.localWindAndShelterParameters, elapsedSeconds);
    float3 outwardUnit;
    const float3 centerEyeRelative = projectPlanetChartPointToEyeRelativeMeters(
        surfaceUniforms, displacedChartMeters.xz, displacedChartMeters.y, outwardUnit);
    const float nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    const float linearCenterDepth = dot(centerEyeRelative, cameraFrame.viewLookAndNearPlaneMeters.xyz);
    if (linearCenterDepth <= nearPlaneMeters + 0.05) {
        return result;
    }

    const float4 clipCenter = mul(surfaceUniforms.viewProjection, float4(centerEyeRelative, 1.0));
    if (clipCenter.w <= nearPlaneMeters) {
        return result;
    }
    const float2 normalizedDevice = clipCenter.xy / clipCenter.w;
    const float2 viewportSize = float2(cameraFrame.viewportExtentAndReserved.xy);
    const float2 viewportOrigin = cameraFrame.viewportOriginAndInverseSize.xy;
    const float2 screenCenterPixel = viewportOrigin +
        float2(normalizedDevice.x * 0.5 + 0.5, 0.5 - normalizedDevice.y * 0.5) * viewportSize;

    buildSurfelWorldOrthonormalBasis(surfel.chartNormalUnit, outwardUnit, surfel.azimuthRadians,
                                     result.tangentUnit, result.normalUnit, result.bitangentUnit);

    // Exact oriented ellipsoid projection onto camera right/up axes avoids 2.5-4x isotropic sphere AABB inflation.
    const float3 rawSemiAxes = computeSurfelEllipsoidSemiAxesMeters(surfel);
    const float3 viewRightUnit = normalize(cameraFrame.viewRightScaledAndFarPlaneMeters.xyz);
    const float3 viewUpUnit = normalize(cameraFrame.viewUpScaledAndReserved.xyz);
    const float verticalTangentScale = max(length(cameraFrame.viewUpScaledAndReserved.xyz), 1.0e-4);
    const float pixelsPerMeterAtDepth = (0.5 * viewportSize.y) / max(linearCenterDepth * verticalTangentScale, 1.0e-4);
    const float perspectiveEdgeMargin = 1.0 + min(length(normalizedDevice) * 0.16, 0.22);

    const float3 projectedRightComponents = float3(
        rawSemiAxes.x * dot(result.tangentUnit, viewRightUnit),
        rawSemiAxes.y * dot(result.normalUnit, viewRightUnit),
        rawSemiAxes.z * dot(result.bitangentUnit, viewRightUnit));
    const float3 projectedUpComponents = float3(
        rawSemiAxes.x * dot(result.tangentUnit, viewUpUnit),
        rawSemiAxes.y * dot(result.normalUnit, viewUpUnit),
        rawSemiAxes.z * dot(result.bitangentUnit, viewUpUnit));
    const float2 trueHalfExtentPixels =
        float2(length(projectedRightComponents), length(projectedUpComponents)) *
        (pixelsPerMeterAtDepth * perspectiveEdgeMargin);
    const float maximumTrueRadiusPixels = max(trueHalfExtentPixels.x, trueHalfExtentPixels.y);
    const float projectedDiameterPixels = 2.0 * maximumTrueRadiusPixels;

    float3 effectiveSemiAxes = rawSemiAxes;
    float2 rasterHalfExtentPixels = trueHalfExtentPixels;
    if (enforceMinimumSmallRadius && maximumTrueRadiusPixels < gpuSurfelMinimumSmallRasterRadiusPixels) {
        const float scaleUpFactor =
            gpuSurfelMinimumSmallRasterRadiusPixels / max(maximumTrueRadiusPixels, 1.0e-4);
        effectiveSemiAxes = rawSemiAxes * min(scaleUpFactor, 6.0);
        rasterHalfExtentPixels = min(trueHalfExtentPixels * min(scaleUpFactor, 6.0),
                                     float2(gpuSurfelMinimumSmallRasterRadiusPixels, gpuSurfelMinimumSmallRasterRadiusPixels));
        rasterHalfExtentPixels = max(rasterHalfExtentPixels, float2(0.55, 0.55));
    }

    result.visible = true;
    result.centerEyeRelativeMeters = centerEyeRelative;
    result.effectiveSemiAxesMeters = effectiveSemiAxes;
    result.linearCenterDepthMeters = linearCenterDepth;
    result.projectedDiameterPixels = projectedDiameterPixels;
    result.screenCenterPixel = screenCenterPixel;
    result.screenHalfExtentPixels = rasterHalfExtentPixels;
    return result;
}

struct SmallSurfelRasterBounds {
    bool valid;
    int minimumPixelX;
    int maximumPixelX;
    int minimumPixelY;
    int maximumPixelY;
    uint targetWidth;
    float nearPlaneMeters;
    float farPlaneMeters;
    float3 inverseSemiAxesPerMeter;
};

SmallSurfelRasterBounds computeSmallSurfelRasterBounds(EvaluatedSurfelProjection projection,
                                                       VisibilityCameraFrameUniforms cameraFrame) {
    SmallSurfelRasterBounds bounds;
    bounds.valid = projection.visible;
    bounds.targetWidth = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeight = cameraFrame.targetAndViewportDimensions.y;
    const int viewportOriginX = int(cameraFrame.targetAndViewportDimensions.z);
    const int viewportOriginY = int(cameraFrame.targetAndViewportDimensions.w);
    const int viewportMaximumX = min(viewportOriginX + int(cameraFrame.viewportExtentAndReserved.x) - 1, int(bounds.targetWidth) - 1);
    const int viewportMaximumY = min(viewportOriginY + int(cameraFrame.viewportExtentAndReserved.y) - 1, int(targetHeight) - 1);
    const float2 clampedHalfExtentPixels = min(projection.screenHalfExtentPixels + float2(0.5, 0.5), float2(4.75, 4.75));
    bounds.minimumPixelX = clamp(int(floor(projection.screenCenterPixel.x - clampedHalfExtentPixels.x)), viewportOriginX, viewportMaximumX);
    bounds.maximumPixelX = clamp(int(floor(projection.screenCenterPixel.x + clampedHalfExtentPixels.x)), viewportOriginX, viewportMaximumX);
    bounds.minimumPixelY = clamp(int(floor(projection.screenCenterPixel.y - clampedHalfExtentPixels.y)), viewportOriginY, viewportMaximumY);
    bounds.maximumPixelY = clamp(int(floor(projection.screenCenterPixel.y + clampedHalfExtentPixels.y)), viewportOriginY, viewportMaximumY);
    bounds.nearPlaneMeters = max(cameraFrame.viewLookAndNearPlaneMeters.w, 0.05);
    bounds.farPlaneMeters = max(cameraFrame.viewRightScaledAndFarPlaneMeters.w, 100.0);
    bounds.inverseSemiAxesPerMeter = 1.0 / max(projection.effectiveSemiAxesMeters, float3(1.0e-4, 1.0e-4, 1.0e-4));
    return bounds;
}

uint evaluateSmallSurfelPixelDepthAndLinearIndex(EvaluatedSurfelProjection projection, SmallSurfelRasterBounds bounds,
                                               VisibilityCameraFrameUniforms cameraFrame, int pixelX, int pixelY,
                                               out uint pixelLinearIndexOut) {
    const uint2 pixelCoordinate = uint2(uint(pixelX), uint(pixelY));
    pixelLinearIndexOut = pixelCoordinate.y * bounds.targetWidth + pixelCoordinate.x;
    const VisibilityPixelRayFrame rayFrame = computeVisibilityPixelRayFrame(pixelCoordinate, cameraFrame);
    float hitLinearDepthMeters = 0.0;
    float3 unusedLocalHitUnit;
    if (!intersectOrientedSurfelEllipsoid(projection.centerEyeRelativeMeters, projection.tangentUnit,
                                          projection.normalUnit, projection.bitangentUnit,
                                          bounds.inverseSemiAxesPerMeter, rayFrame.centerRay, bounds.nearPlaneMeters,
                                          hitLinearDepthMeters, unusedLocalHitUnit)) {
        return 0u;
    }
    const float deviceDepth =
        convertLinearViewDepthToReversedZ(hitLinearDepthMeters, bounds.nearPlaneMeters, bounds.farPlaneMeters);
    return (deviceDepth > 0.0 && deviceDepth < 1.0) ? asuint(deviceDepth) : 0u;
}
