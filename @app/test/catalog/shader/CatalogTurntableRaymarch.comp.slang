// Pass 2 (Fast Raymarch + Shadow + AO Compute): zero VolumeStack ALU in the march loop!
// Traces analytic rock/material primitives directly OR hardware-trilinear 128^3 baked VolumeStack Sampler3D at 150+ FPS.

#include "CatalogTurntablePrimitives.slang"

#ifdef DERIVEAN_DXIL
Sampler3D specimenVolumeTexture : register(t0, space0) : register(s0, space0);
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples : register(u0, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples;
Sampler3D specimenVolumeTexture;
#endif

float sampleBakedSpecimenVolumeMeters(float3 pointMeters) {
    float3 volumeMinimumMeters;
    float3 volumeMaximumMeters;
    computeCatalogVolumeBoundsMeters(frameUniforms, volumeMinimumMeters, volumeMaximumMeters);
    const float3 volumeSpanMeters = max(volumeMaximumMeters - volumeMinimumMeters, float3(1.0e-3, 1.0e-3, 1.0e-3));
    const float3 normalizedCoordinates = (pointMeters - volumeMinimumMeters) / volumeSpanMeters;
    const float3 clampedCoordinates = saturate(normalizedCoordinates);
    const float3 scaledTexel =
        (clampedCoordinates * float(catalogSpecimenVolumeDimension - 1u) + float3(0.5, 0.5, 0.5)) /
        float(catalogSpecimenVolumeDimension);
    const float sampledDistance = specimenVolumeTexture.SampleLevel(scaledTexel, 0.0).x;
    const float3 outsideOffset = max(volumeMinimumMeters - pointMeters, float3(0.0, 0.0, 0.0)) +
                                 max(pointMeters - volumeMaximumMeters, float3(0.0, 0.0, 0.0));
    return sampledDistance + length(outsideOffset);
}

float evaluateStudioPlinthSignedDistanceMeters(float3 pointMeters) {
    const float plinthRadius = frameUniforms.skyZenithIrradianceAndPlinthRadius.w;
    const float plinthHalfThickness = clamp(plinthRadius * 0.045, 0.08, 0.55);
    const float bevelRadius = clamp(plinthHalfThickness * 0.25, 0.015, 0.12);
    return evaluateCylinderSignedDistanceMeters(
        pointMeters - float3(0.0, -plinthHalfThickness, 0.0), plinthRadius, plinthHalfThickness, bevelRadius);
}

float evaluateFastSpecimenSignedDistanceMeters(float3 pointMeters) {
    if (frameUniforms.specimenConfiguration.w != 0u) {
        return sampleBakedSpecimenVolumeMeters(pointMeters);
    }
    return evaluateCatalogPrimitiveSpecimen(frameUniforms, geologicalUniforms, pointMeters).signedDistanceMeters;
}

float3 computeFastNormalUnit(float3 pointMeters, bool isPlinth, float epsilonMeters) {
    static const float3 directions[4] = {
        float3(1.0, -1.0, -1.0),
        float3(-1.0, -1.0, 1.0),
        float3(-1.0, 1.0, -1.0),
        float3(1.0, 1.0, 1.0),
    };
    float3 gradient = float3(0.0, 0.0, 0.0);
    [loop]
    for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
        const float3 tapPoint = pointMeters + directions[tapIndex] * epsilonMeters;
        const float tapDistance =
            isPlinth ? evaluateStudioPlinthSignedDistanceMeters(tapPoint) : evaluateFastSpecimenSignedDistanceMeters(tapPoint);
        gradient += directions[tapIndex] * tapDistance;
    }
    const float gradientLength = length(gradient);
    return gradientLength > 1.0e-6 ? (gradient / gradientLength) : float3(0.0, 1.0, 0.0);
}

float evaluateFastSoftShadowVisibility(float3 hitPointMeters, float3 surfaceNormalUnit, float voxelSizeMeters) {
    const float3 sunDirectionUnit = frameUniforms.sunDirectionAndElevationSine.xyz;
    if (dot(surfaceNormalUnit, sunDirectionUnit) <= -0.06) {
        return 0.0;
    }
    const float3 halfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
    const float maximumSpan = max(halfExtents.x, max(halfExtents.y, halfExtents.z)) * 2.4;
    const float3 boxMinimum = float3(-halfExtents.x - 0.5, -0.05, -halfExtents.z - 0.5);
    const float3 boxMaximum = float3(halfExtents.x + 0.5, halfExtents.y * 2.0 + 0.5, halfExtents.z + 0.5);
    const bool isLandform = frameUniforms.specimenConfiguration.w != 0u;
    const float normalBiasMeters =
        isLandform ? max(voxelSizeMeters * 1.35, 0.14) : clamp(maximumSpan * 0.004, 0.012, 0.08);
    const float3 shadowOrigin = hitPointMeters + surfaceNormalUnit * normalBiasMeters;
    float boxEntry = 0.0;
    float boxExit = 0.0;
    if (!intersectCatalogBoundingBox(shadowOrigin, sunDirectionUnit, boxMinimum, boxMaximum, boxEntry, boxExit)) {
        return 1.0;
    }
    const float minimumStep = isLandform ? max(voxelSizeMeters * 0.55, 0.08) : clamp(maximumSpan * 0.005, 0.012, 0.10);
    const float maximumRayDistance = min(boxExit, maximumSpan);
    float rayDistance = max(boxEntry, minimumStep);
    float shadowVisibility = 1.0;
    [loop]
    for (uint stepIndex = 0u; stepIndex < 32u; ++stepIndex) {
        if (rayDistance >= maximumRayDistance) {
            break;
        }
        const float distance = evaluateFastSpecimenSignedDistanceMeters(shadowOrigin + sunDirectionUnit * rayDistance);
        if (distance < 0.004) {
            return 0.0;
        }
        shadowVisibility = min(shadowVisibility, saturate(6.0 * distance / rayDistance));
        rayDistance += max(distance * (isLandform ? 0.55 : 0.90), minimumStep);
    }
    return saturate(shadowVisibility);
}

float evaluateFastAmbientOcclusion(float3 hitPointMeters, float3 surfaceNormalUnit) {
    const float3 halfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
    const float characteristicScale = clamp(max(halfExtents.x, max(halfExtents.y, halfExtents.z)) * 0.15, 0.15, 1.8);
    static const float tapMultipliers[5] = {0.10, 0.24, 0.50, 0.95, 1.65};
    float occlusionAccumulator = 0.0;
    float tapWeight = 0.55;
    [loop]
    for (uint tapIndex = 0u; tapIndex < 5u; ++tapIndex) {
        const float probeDistance = characteristicScale * tapMultipliers[tapIndex];
        const float3 probePoint = hitPointMeters + surfaceNormalUnit * probeDistance;
        const float nearestObstacle = min(evaluateFastSpecimenSignedDistanceMeters(probePoint), probePoint.y);
        occlusionAccumulator += tapWeight * max(probeDistance - nearestObstacle, 0.0) / max(probeDistance, 1.0e-3);
        tapWeight *= 0.62;
    }
    return clamp(1.0 - occlusionAccumulator * 0.72, 0.26, 1.0);
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint viewportWidth = uint(max(frameUniforms.viewportOriginAndSizePixels.z, 1.0));
    const uint viewportHeight = uint(max(frameUniforms.viewportOriginAndSizePixels.w, 1.0));
    if (threadIdentifier.x >= viewportWidth || threadIdentifier.y >= viewportHeight) {
        return;
    }
    const uint pixelLinearIndex = threadIdentifier.y * viewportWidth + threadIdentifier.x;
    const float2 normalizedPosition = float2(
        ((float(threadIdentifier.x) + 0.5) / float(viewportWidth)) * 2.0 - 1.0,
        1.0 - ((float(threadIdentifier.y) + 0.5) / float(viewportHeight)) * 2.0);
    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 rayDirectionUnit = normalize(
        frameUniforms.cameraForwardAndExposureScale.xyz +
        frameUniforms.cameraRightScaledAndAspectRatio.xyz * normalizedPosition.x +
        frameUniforms.cameraUpScaledAndViewportHeightPixels.xyz * normalizedPosition.y);

    const float3 halfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
    const float plinthRadius = frameUniforms.skyZenithIrradianceAndPlinthRadius.w;
    const float plinthThickness = clamp(plinthRadius * 0.045, 0.08, 0.55) * 2.0;
    const float horizontalBound = max(plinthRadius + 0.5, max(halfExtents.x, halfExtents.z) + 0.8);
    const float3 sceneBoxMinimum = float3(-horizontalBound, -plinthThickness - 0.15, -horizontalBound);
    const float3 sceneBoxMaximum = float3(horizontalBound, halfExtents.y * 2.0 + 0.8, horizontalBound);

    CatalogTurntableGeometrySample outputSample;
    outputSample.surfaceSample.word0 = uint4(0u, 0u, 0u, 0u);
    outputSample.surfaceSample.word1 = uint4(0u, 0u, 0u, 0u);
    outputSample.hitPointAndEyeDistanceMeters = float4(rayDirectionUnit, 0.0);
    outputSample.geometricNormalAndLightingFactors =
        float4(0.0, 1.0, 0.0, asfloat(packUnorm8x4Words(float4(1.0, 1.0, 0.0, 0.0))));

    float entryDistance = 0.0;
    float exitDistance = 0.0;
    if (intersectCatalogBoundingBox(rayOrigin, rayDirectionUnit, sceneBoxMinimum, sceneBoxMaximum, entryDistance,
                                    exitDistance)) {
        const bool isLandform = frameUniforms.specimenConfiguration.w != 0u;
        const float voxelSizeMeters =
            (max(halfExtents.x, max(halfExtents.y, halfExtents.z)) * 2.0 + 2.0 * catalogVolumePaddingMeters) /
            float(catalogSpecimenVolumeDimension - 1u);
        const float maximumLandformStep = voxelSizeMeters * 0.85;
        const float coneAnglePerPixel = (2.0 * verticalHalfTangent) / float(viewportHeight);
        float rayDistance = entryDistance;
        float previousDistance = entryDistance;
        bool hitSurface = false;
        bool hitPlinth = false;

        [loop]
        for (uint stepIndex = 0u; stepIndex < 160u; ++stepIndex) {
            if (rayDistance > exitDistance) {
                break;
            }
            const float3 samplePoint = rayOrigin + rayDirectionUnit * rayDistance;
            const float specimenDistance = evaluateFastSpecimenSignedDistanceMeters(samplePoint);
            const float plinthDistance = evaluateStudioPlinthSignedDistanceMeters(samplePoint);
            const float nearestDistance = min(specimenDistance, plinthDistance);
            const float hitThreshold = max(rayDistance * coneAnglePerPixel * 0.45, 0.0015);
            if (nearestDistance <= hitThreshold) {
                float lowDistance = previousDistance;
                float highDistance = rayDistance;
                [loop]
                for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
                    const float midpointDistance = 0.5 * (lowDistance + highDistance);
                    const float3 midpointMeters = rayOrigin + rayDirectionUnit * midpointDistance;
                    if (min(evaluateFastSpecimenSignedDistanceMeters(midpointMeters),
                            evaluateStudioPlinthSignedDistanceMeters(midpointMeters)) <= 0.0) {
                        highDistance = midpointDistance;
                    } else {
                        lowDistance = midpointDistance;
                    }
                }
                rayDistance = highDistance;
                const float3 refinedPoint = rayOrigin + rayDirectionUnit * rayDistance;
                hitPlinth =
                    evaluateStudioPlinthSignedDistanceMeters(refinedPoint) < evaluateFastSpecimenSignedDistanceMeters(refinedPoint);
                hitSurface = true;
                break;
            }
            previousDistance = rayDistance;
            const float rawStep = nearestDistance * (isLandform ? 0.62 : 0.90);
            const float boundedStep =
                (isLandform && nearestDistance < voxelSizeMeters * 3.5) ? min(rawStep, maximumLandformStep) : rawStep;
            rayDistance += max(boundedStep, hitThreshold);
        }

        if (hitSurface) {
            const float3 hitPoint = rayOrigin + rayDirectionUnit * rayDistance;
            const float pixelConeRadius = max(rayDistance * coneAnglePerPixel, 0.0012);
            if (hitPlinth) {
                const float3 plinthNormal =
                    computeFastNormalUnit(hitPoint, true, clamp(pixelConeRadius * 1.5, 0.002, 0.03));
                const float shadowVisibility = evaluateFastSoftShadowVisibility(hitPoint, plinthNormal, voxelSizeMeters);
                const float specimenGap = evaluateFastSpecimenSignedDistanceMeters(hitPoint + float3(0.0, 0.02, 0.0));
                const float contactOcclusion =
                    lerp(0.42, 1.0, smoothstep(0.0, max(plinthRadius * 0.22, 0.35), specimenGap));
                outputSample.hitPointAndEyeDistanceMeters = float4(hitPoint, rayDistance);
                outputSample.geometricNormalAndLightingFactors = float4(
                    plinthNormal, asfloat(packUnorm8x4Words(float4(shadowVisibility, contactOcclusion, 1.0, 0.0))));
            } else {
                const float normalEpsilon = isLandform ? max(voxelSizeMeters * 0.65, 0.02)
                                                       : clamp(rayDistance * 0.0012, 0.002, 0.025);
                const float3 normalUnit = computeFastNormalUnit(hitPoint, false, normalEpsilon);
                const float shadowVisibility = evaluateFastSoftShadowVisibility(hitPoint, normalUnit, voxelSizeMeters);
                const float ambientOcclusion = evaluateFastAmbientOcclusion(hitPoint, normalUnit);
                if (!isLandform) {
                    const CatalogPrimitiveEvaluation primitive =
                        evaluateCatalogPrimitiveSpecimen(frameUniforms, geologicalUniforms, hitPoint);
                    outputSample.surfaceSample =
                        buildCatalogPrimitiveResolvedSurfaceSample(frameUniforms, primitive, normalUnit, pixelConeRadius);
                }
                outputSample.hitPointAndEyeDistanceMeters = float4(hitPoint, rayDistance);
                outputSample.geometricNormalAndLightingFactors = float4(
                    normalUnit, asfloat(packUnorm8x4Words(float4(shadowVisibility, ambientOcclusion, 0.5, 0.0))));
            }
        }
    }

    geometrySamples[pixelLinearIndex] = outputSample;
}
