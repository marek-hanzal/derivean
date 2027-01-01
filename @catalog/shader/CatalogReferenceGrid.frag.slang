// Always-visible flat hierarchical halving scale-reference grid overlay for @catalog.
// Reconstructs the exact primary view ray shared by Macro Landscape and Turntable renderers, analytically intersects
// y = referencePlaneElevationMeters, and evaluates exact L2 screen-space pixel footprints for moire-free dual-contrast
// recursive halving lines (1, 2, 4, 8, 16, 32, 64, 128 divisions) composited with premultiplied alpha over terrain.

// Matches C++ CatalogReferenceGridUniforms (96 bytes, 6 x 16B std140).
struct CatalogReferenceGridUniforms {
    float4 cameraOriginAndVerticalHalfTangent;
    float4 cameraForwardAndAspectRatio;
    float4 cameraRightUnitAndDomainSpanMeters;
    float4 cameraUpUnitAndPlaneElevationMeters;
    float4 viewportOriginAndSizePixels;
    float4 opacityAndPixelScaleParameters;
};

#ifdef DERIVEAN_DXIL
ConstantBuffer<CatalogReferenceGridUniforms> referenceGridUniforms : register(b0, space3);
#else
ConstantBuffer<CatalogReferenceGridUniforms> referenceGridUniforms;
#endif

struct CatalogReferenceGridFragmentInput {
    float4 clipPosition : SV_Position;
    float2 viewportNormalizedPosition : TEXCOORD0;
};

void accumulateGridStroke(float distancePixels, float lineHalfWidthLogicalPixels, float peakLineAlpha,
                          float peakHaloAlpha, float3 strokeColor, float tierVisibilityWeight, float pixelScaleFactor,
                          inout float3 bestLineColor, inout float bestLineAlpha, inout float bestHaloAlpha) {
    if (tierVisibilityWeight <= 1.0e-4) {
        return;
    }
    const float halfWidthPixels = max(lineHalfWidthLogicalPixels * pixelScaleFactor, 0.45);
    const float lineFeatherPixels = 0.65;
    const float lineCoverage =
        1.0 - smoothstep(max(halfWidthPixels - lineFeatherPixels, 0.0), halfWidthPixels + lineFeatherPixels,
                         distancePixels);

    const float haloHalfWidthPixels = halfWidthPixels + 1.10 * pixelScaleFactor;
    const float haloFeatherPixels = 0.85;
    const float haloCoverage =
        1.0 - smoothstep(max(haloHalfWidthPixels - haloFeatherPixels, 0.0), haloHalfWidthPixels + haloFeatherPixels,
                         distancePixels);

    const float candidateLineAlpha = lineCoverage * peakLineAlpha * tierVisibilityWeight;
    const float candidateHaloAlpha = haloCoverage * peakHaloAlpha * tierVisibilityWeight;
    if (candidateLineAlpha > bestLineAlpha) {
        bestLineAlpha = candidateLineAlpha;
        bestLineColor = strokeColor;
    }
    bestHaloAlpha = max(bestHaloAlpha, candidateHaloAlpha);
}

void evaluateHalvingGridTier(float2 normalizedCoordinates, float domainSpanMeters, float2 safeFootprintMetersPerPixel,
                             float pixelScaleFactor, float interiorDomainMask, float divisionCount,
                             float lineHalfWidthLogicalPixels, float peakLineAlpha, float peakHaloAlpha,
                             float3 strokeColor, float minimumCellLogicalPixels, float fullCellLogicalPixels,
                             inout float3 bestLineColor, inout float bestLineAlpha, inout float bestHaloAlpha) {
    const float cellSpacingMeters = domainSpanMeters / divisionCount;
    const float2 cellLogicalPixels = cellSpacingMeters / (safeFootprintMetersPerPixel * pixelScaleFactor);
    const float controllingCellLogicalPixels = min(cellLogicalPixels.x, cellLogicalPixels.y);
    const float resolutionFade =
        smoothstep(minimumCellLogicalPixels, fullCellLogicalPixels, controllingCellLogicalPixels);
    const float visibilityWeight = resolutionFade * interiorDomainMask;
    if (visibilityWeight <= 1.0e-4) {
        return;
    }

    const float2 scaledCoordinates = normalizedCoordinates * divisionCount;
    const float2 nearestLineFraction = abs(frac(scaledCoordinates + float2(0.5, 0.5)) - float2(0.5, 0.5));
    const float2 distanceMeters = nearestLineFraction * cellSpacingMeters;
    const float2 distancePixels = distanceMeters / safeFootprintMetersPerPixel;
    const float nearestDistancePixels = min(distancePixels.x, distancePixels.y);

    accumulateGridStroke(nearestDistancePixels, lineHalfWidthLogicalPixels, peakLineAlpha, peakHaloAlpha, strokeColor,
                         visibilityWeight, pixelScaleFactor, bestLineColor, bestLineAlpha, bestHaloAlpha);
}

[shader("fragment")]
float4 fragmentMain(CatalogReferenceGridFragmentInput input) : SV_Target {
    const float3 cameraOriginMeters = referenceGridUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = referenceGridUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 cameraForwardUnit = referenceGridUniforms.cameraForwardAndAspectRatio.xyz;
    const float aspectRatio = referenceGridUniforms.cameraForwardAndAspectRatio.w;
    const float3 cameraRightUnit = referenceGridUniforms.cameraRightUnitAndDomainSpanMeters.xyz;
    const float domainSpanMeters = max(referenceGridUniforms.cameraRightUnitAndDomainSpanMeters.w, 1.0);
    const float3 cameraUpUnit = referenceGridUniforms.cameraUpUnitAndPlaneElevationMeters.xyz;
    const float referencePlaneElevationMeters = referenceGridUniforms.cameraUpUnitAndPlaneElevationMeters.w;
    const float viewportHeightPixels = max(referenceGridUniforms.viewportOriginAndSizePixels.w, 1.0);
    const float globalOpacity = saturate(referenceGridUniforms.opacityAndPixelScaleParameters.x);
    const float pixelScaleFactor = max(referenceGridUniforms.opacityAndPixelScaleParameters.y, 1.0);

    const float3 unnormalizedRayDirection =
        cameraForwardUnit +
        cameraRightUnit * (input.viewportNormalizedPosition.x * verticalHalfTangent * aspectRatio) +
        cameraUpUnit * (input.viewportNormalizedPosition.y * verticalHalfTangent);
    const float rayDirectionLength = max(length(unnormalizedRayDirection), 1.0e-6);
    const float verticalRayDirectionUnit = unnormalizedRayDirection.y / rayDirectionLength;
    const float grazingAngleFade = smoothstep(0.015, 0.085, abs(verticalRayDirectionUnit));
    if (grazingAngleFade <= 1.0e-4 || abs(unnormalizedRayDirection.y) < 1.0e-5) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float planeParameter = (referencePlaneElevationMeters - cameraOriginMeters.y) / unnormalizedRayDirection.y;
    if (planeParameter <= 0.0) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float2 planeHorizontalMeters = cameraOriginMeters.xz + unnormalizedRayDirection.xz * planeParameter;
    const float halfDomainSpanMeters = domainSpanMeters * 0.5;

    // Exact analytical screen-space Jacobian of the ray-plane intersection (rotation-invariant L2 pixel footprint,
    // zero 2x2 finite-difference quad artifacts across horizon or domain boundaries).
    const float angularStepPerPixel = (2.0 * verticalHalfTangent) / viewportHeightPixels;
    const float inverseVerticalRay = 1.0 / unnormalizedRayDirection.y;
    const float jacobianScale = planeParameter * angularStepPerPixel;
    const float2 derivativeAlongScreenX =
        jacobianScale * (cameraRightUnit.xz - (cameraRightUnit.y * inverseVerticalRay) * unnormalizedRayDirection.xz);
    const float2 derivativeAlongScreenY =
        jacobianScale * (cameraUpUnit.xz - (cameraUpUnit.y * inverseVerticalRay) * unnormalizedRayDirection.xz);
    const float2 footprintMetersPerPixel = float2(
        sqrt(derivativeAlongScreenX.x * derivativeAlongScreenX.x + derivativeAlongScreenY.x * derivativeAlongScreenY.x),
        sqrt(derivativeAlongScreenX.y * derivativeAlongScreenX.y + derivativeAlongScreenY.y * derivativeAlongScreenY.y));
    const float2 safeFootprintMetersPerPixel = max(footprintMetersPerPixel, float2(1.0e-5, 1.0e-5));

    const float2 absoluteHorizontalMeters = abs(planeHorizontalMeters);
    const float2 outsideMeters = max(absoluteHorizontalMeters - float2(halfDomainSpanMeters, halfDomainSpanMeters),
                                     float2(0.0, 0.0));
    const float2 outsideAxisPixels = outsideMeters / safeFootprintMetersPerPixel;
    const float outsideDistancePixels = length(outsideAxisPixels);
    if (outsideDistancePixels > 5.0 * pixelScaleFactor) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float interiorDomainMask = 1.0 - smoothstep(0.0, 0.85, outsideDistancePixels);
    const float2 normalizedCoordinates =
        (planeHorizontalMeters + float2(halfDomainSpanMeters, halfDomainSpanMeters)) / domainSpanMeters;

    float3 bestLineColor = float3(0.0, 0.0, 0.0);
    float bestLineAlpha = 0.0;
    float bestHaloAlpha = 0.0;

    // Tier 0: Outer perimeter border (exact square boundary [-halfSpan, +halfSpan]^2, divisions = 1).
    const float verticalEdgePixels =
        length(float2(abs(absoluteHorizontalMeters.x - halfDomainSpanMeters) / safeFootprintMetersPerPixel.x,
                      outsideAxisPixels.y));
    const float horizontalEdgePixels =
        length(float2(abs(absoluteHorizontalMeters.y - halfDomainSpanMeters) / safeFootprintMetersPerPixel.y,
                      outsideAxisPixels.x));
    const float perimeterDistancePixels = min(verticalEdgePixels, horizontalEdgePixels);
    accumulateGridStroke(perimeterDistancePixels, 1.05, 0.94, 0.62, float3(0.38, 0.90, 0.76), 1.0, pixelScaleFactor,
                         bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 1: Primary halves (exact center cross x = 0, z = 0; 5 km on 10x10 km, 4 m on 8x8 m).
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 2.0, 0.85, 0.86, 0.56, float3(0.94, 0.98, 0.97), 6.0, 14.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 2: Quarters (2.5 km on 10x10 km, 2 m on 8x8 m).
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 4.0, 0.68, 0.68, 0.44, float3(0.76, 0.91, 0.88), 8.0, 20.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 3: Eighths (1.25 km on 10x10 km, 1 m on 8x8 m).
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 8.0, 0.56, 0.48, 0.32, float3(0.66, 0.84, 0.84), 10.0, 26.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 4: Sixteenths (625 m on 10x10 km, 0.5 m on 8x8 m).
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 16.0, 0.48, 0.30, 0.22, float3(0.60, 0.78, 0.80), 14.0, 36.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 5: 32nds (312.5 m on 10x10 km, 0.25 m on 8x8 m) — fades in smoothly on close-up inspection.
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 32.0, 0.46, 0.34, 0.24, float3(0.58, 0.78, 0.81), 24.0, 48.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 6: 64ths (156.25 m on 10x10 km, 0.125 m on 8x8 m) — fades in smoothly on tighter close-ups.
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 64.0, 0.44, 0.28, 0.20, float3(0.56, 0.76, 0.80), 24.0, 50.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    // Tier 7: 128ths (78.125 m on 10x10 km) — fades in smoothly when flying very close to terrain.
    evaluateHalvingGridTier(normalizedCoordinates, domainSpanMeters, safeFootprintMetersPerPixel, pixelScaleFactor,
                            interiorDomainMask, 128.0, 0.42, 0.24, 0.18, float3(0.54, 0.74, 0.79), 24.0, 52.0,
                            bestLineColor, bestLineAlpha, bestHaloAlpha);

    const float combinedVisibility = grazingAngleFade * globalOpacity;
    const float finalLineAlpha = saturate(bestLineAlpha * combinedVisibility);
    const float finalHaloAlpha = saturate(bestHaloAlpha * combinedVisibility);
    if (finalLineAlpha <= 1.0e-4 && finalHaloAlpha <= 1.0e-4) {
        return float4(0.0, 0.0, 0.0, 0.0);
    }

    const float3 haloColor = float3(0.025, 0.042, 0.058);
    const float4 premultipliedHalo = float4(haloColor * finalHaloAlpha, finalHaloAlpha);
    const float4 premultipliedLine = float4(bestLineColor * finalLineAlpha, finalLineAlpha);
    return premultipliedLine + premultipliedHalo * (1.0 - finalLineAlpha);
}
