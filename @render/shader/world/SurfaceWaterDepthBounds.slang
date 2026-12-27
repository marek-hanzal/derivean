// Reversed-Z half-resolution depth-bounds inversion, sub-block near/far scanline resolution, and pre-aerial-perspective
// seabed radiance recovery shared by Pass 2 translucent water refraction.
#pragma once

// Reconstructs linear Euclidean ray distance from a reversed-Z opaque depth sample (VolumetricPlume parity).
float reconstructRayDistanceFromReversedZDepth(float sceneDepthReversedZ, float nearPlaneMeters, float farPlaneMeters,
                                               float rayLookCosine) {
    const float safeNearPlaneMeters = max(nearPlaneMeters, 0.01);
    const float safeFarPlaneMeters = max(farPlaneMeters, safeNearPlaneMeters + 1.0);
    const float linearViewDepthMeters =
        (safeFarPlaneMeters * safeNearPlaneMeters) /
        max(safeNearPlaneMeters + sceneDepthReversedZ * (safeFarPlaneMeters - safeNearPlaneMeters), 1.0e-6);
    return linearViewDepthMeters / max(rayLookCosine, 1.0e-4);
}

// Resolves whether a full-resolution screen position lies on the near (0) or far (1) side of its 2x2 depth block
// along a receding water surface, eliminating even/odd scanline depth alternation without quad derivatives.
float computeSubBlockFarDepthWeight(float2 pixelPosition, float4x4 viewProjection, float3 eyeRayUnit,
                                    float3 radialUpUnit) {
    const float planeSlopeSign = dot(eyeRayUnit, radialUpUnit) <= 0.0 ? 1.0 : -1.0;
    const float slopeHorizontal = planeSlopeSign * dot(viewProjection[0].xyz, radialUpUnit);
    const float slopeVertical = planeSlopeSign * dot(-viewProjection[1].xyz, radialUpUnit);
    const float halfBlockSlopeSpan = 0.5 * (abs(slopeHorizontal) + abs(slopeVertical));
    if (halfBlockSlopeSpan <= 1.0e-5) {
        return 1.0;
    }
    const float2 subBlockOffset = frac(max(pixelPosition, float2(0.0, 0.0)) * 0.5) * 2.0 - float2(1.0, 1.0);
    return saturate(0.5 + 0.5 * (subBlockOffset.x * slopeHorizontal + subBlockOffset.y * slopeVertical) /
                              halfBlockSlopeSpan);
}

// Analytically extends homogeneous near-ground aerial perspective from eye-to-water distance to eye-to-seabed
// distance so Pass 1 atmospheric extinction & inscatter accrued across the submerged segment (especially in
// dense 92-bar Venusian/Hadean atmospheres) are inverted cleanly without a second atmospheric raymarch.
void evaluateExtendedSeabedAerialPerspective(float3 waterAirTransmittance, float3 waterAirInscatter,
                                             float waterRayDistanceMeters, float opaqueRayDistanceMeters,
                                             out float3 seabedAirTransmittanceOut, out float3 seabedAirInscatterOut) {
    if (opaqueRayDistanceMeters <= waterRayDistanceMeters + 0.5 || waterRayDistanceMeters < 0.25) {
        seabedAirTransmittanceOut = waterAirTransmittance;
        seabedAirInscatterOut = waterAirInscatter;
        return;
    }
    const float distanceRatio = clamp(opaqueRayDistanceMeters / waterRayDistanceMeters, 1.0, 64.0);
    const float3 safeWaterTransmittance = clamp(waterAirTransmittance, float3(1.0e-4, 1.0e-4, 1.0e-4), float3(1.0, 1.0, 1.0));
    const float3 extendedTransmittance = exp(log(safeWaterTransmittance) * distanceRatio);
    const float3 waterAbsorptance = float3(1.0, 1.0, 1.0) - safeWaterTransmittance;
    const float3 extendedAbsorptance = float3(1.0, 1.0, 1.0) - extendedTransmittance;
    const float3 inscatterRatio = float3(
        waterAbsorptance.r > 1.0e-3 ? (extendedAbsorptance.r / waterAbsorptance.r) : distanceRatio,
        waterAbsorptance.g > 1.0e-3 ? (extendedAbsorptance.g / waterAbsorptance.g) : distanceRatio,
        waterAbsorptance.b > 1.0e-3 ? (extendedAbsorptance.b / waterAbsorptance.b) : distanceRatio
    );
    seabedAirTransmittanceOut = extendedTransmittance;
    seabedAirInscatterOut = waterAirInscatter * inscatterRatio;
}

float3 recoverPreAerialPerspectiveSeabedRadianceRgb(float3 sampledOpaqueRgb, float3 seabedAirTransmittance,
                                                  float3 seabedAirInscatter, float requestedExposure,
                                                  bool useLinearHdrPipeline) {
    const float cameraExposure = requestedExposure > 0.0 ? requestedExposure : 0.94;
    const float3 linearOpaqueCopyRadiance = useLinearHdrPipeline
        ? (max(sampledOpaqueRgb, float3(0.0, 0.0, 0.0)) / cameraExposure)
        : (pow(saturate(sampledOpaqueRgb), float3(2.2, 2.2, 2.2)) / cameraExposure);
    const float3 recoveredRadiance =
        (linearOpaqueCopyRadiance - seabedAirInscatter) / max(seabedAirTransmittance, float3(0.02, 0.02, 0.02));
    return clamp(recoveredRadiance, float3(0.0, 0.0, 0.0), float3(65000.0, 65000.0, 65000.0));
}

// Computes the continuous scale in [0, 1] that foreshortens a screen-space Snell refraction probe smoothly inside
// the viewport margin instead of hard-snapping across a curved viewport-clipping arc near grazing bottom edges.
float resolveViewportBoundedRefractionProbeScale(float2 currentViewportFraction, float2 rawRefractedViewportFraction) {
    static const float2 minimumMargin = float2(0.015, 0.015);
    static const float2 maximumMargin = float2(0.985, 0.985);
    const float2 delta = rawRefractedViewportFraction - currentViewportFraction;
    float maximumScale = 1.0;
    if (delta.x > 1.0e-5) {
        maximumScale = min(maximumScale, (maximumMargin.x - currentViewportFraction.x) / delta.x);
    } else if (delta.x < -1.0e-5) {
        maximumScale = min(maximumScale, (minimumMargin.x - currentViewportFraction.x) / delta.x);
    }
    if (delta.y > 1.0e-5) {
        maximumScale = min(maximumScale, (maximumMargin.y - currentViewportFraction.y) / delta.y);
    } else if (delta.y < -1.0e-5) {
        maximumScale = min(maximumScale, (minimumMargin.y - currentViewportFraction.y) / delta.y);
    }
    return saturate(maximumScale);
}

// Projects a 3D Snell refraction probe into viewport coordinates and foreshortens it continuously inside margins.
bool projectViewportBoundedRefractionProbe(float4x4 viewProjection, float3 surfaceOffsetFromEyeMeters,
                                           float3 refractedRayUnit, float2 currentViewportFraction,
                                           inout float probePathMetersInOut, out float3 refractedOffsetFromEyeMetersOut,
                                           out float2 refractedViewportFractionOut) {
    refractedOffsetFromEyeMetersOut = surfaceOffsetFromEyeMeters + refractedRayUnit * probePathMetersInOut;
    float4 refractedClip = mul(viewProjection, float4(refractedOffsetFromEyeMetersOut, 1.0));
    float2 refractedNormalizedDevice = refractedClip.xy / max(abs(refractedClip.w), 1.0e-5);
    refractedViewportFractionOut =
        float2(0.5 + 0.5 * refractedNormalizedDevice.x, 0.5 - 0.5 * refractedNormalizedDevice.y);
    if (probePathMetersInOut > 1.0e-4 && refractedClip.w > 0.0) {
        const float boundedScale =
            resolveViewportBoundedRefractionProbeScale(currentViewportFraction, refractedViewportFractionOut);
        if (boundedScale < 0.999) {
            probePathMetersInOut *= boundedScale;
            refractedOffsetFromEyeMetersOut = surfaceOffsetFromEyeMeters + refractedRayUnit * probePathMetersInOut;
            refractedClip = mul(viewProjection, float4(refractedOffsetFromEyeMetersOut, 1.0));
            refractedNormalizedDevice = refractedClip.xy / max(abs(refractedClip.w), 1.0e-5);
            refractedViewportFractionOut =
                float2(0.5 + 0.5 * refractedNormalizedDevice.x, 0.5 - 0.5 * refractedNormalizedDevice.y);
        }
    }
    return probePathMetersInOut > 1.0e-4 && refractedClip.w > 0.0 &&
           all(refractedViewportFractionOut >= float2(0.0, 0.0)) &&
           all(refractedViewportFractionOut <= float2(1.0, 1.0));
}
