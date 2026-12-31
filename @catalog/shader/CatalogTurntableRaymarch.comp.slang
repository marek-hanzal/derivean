// Cohesive Pass 2 (Fast Raymarch + Shadow + AO Compute, 282 lines): traces hardware-trilinear 192^3 baked Sampler3D
// for primary sphere-trace, 32-step soft shadow, and 5-tap AO on ALL specimens, applying bounded cached analytical snap
// + 3-tap forward normal only on baked primitive hit pixels so close-up bevels stay razor-sharp at 70-250+ FPS.

#include "CatalogTurntablePrimitiveResolve.slang"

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
            isPlinth ? evaluateStudioPlinthSignedDistanceMeters(tapPoint) : sampleBakedSpecimenVolumeMeters(tapPoint);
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
    const bool isLandform = frameUniforms.specimenConfiguration.w != catalogVolumeModeBakedPrimitive;
    const float normalBiasMeters =
        isLandform ? max(voxelSizeMeters * 1.35, 0.14) : max(voxelSizeMeters * 1.25, 0.016);
    const float3 shadowOrigin = hitPointMeters + surfaceNormalUnit * normalBiasMeters;
    float boxEntry = 0.0;
    float boxExit = 0.0;
    if (!intersectCatalogBoundingBox(shadowOrigin, sunDirectionUnit, boxMinimum, boxMaximum, boxEntry, boxExit)) {
        return 1.0;
    }
    const float minimumStep =
        isLandform ? max(voxelSizeMeters * 0.55, 0.08) : max(voxelSizeMeters * 0.50, 0.014);
    const float stepScale = isLandform ? 0.55 : 0.72;
    const float maximumRayDistance = min(boxExit, maximumSpan);
    float rayDistance = max(boxEntry, minimumStep);
    float shadowVisibility = 1.0;
    [loop]
    for (uint stepIndex = 0u; stepIndex < 32u; ++stepIndex) {
        if (rayDistance >= maximumRayDistance) {
            break;
        }
        const float distance = sampleBakedSpecimenVolumeMeters(shadowOrigin + sunDirectionUnit * rayDistance);
        if (distance < 0.004) {
            return 0.0;
        }
        shadowVisibility = min(shadowVisibility, saturate(6.0 * distance / rayDistance));
        rayDistance += max(distance * stepScale, minimumStep);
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
        const float nearestObstacle = min(sampleBakedSpecimenVolumeMeters(probePoint), probePoint.y);
        occlusionAccumulator += tapWeight * max(probeDistance - nearestObstacle, 0.0) / max(probeDistance, 1.0e-3);
        tapWeight *= 0.62;
    }
    return clamp(1.0 - occlusionAccumulator * 0.65, 0.40, 1.0);
}

bool tryIntersectStudioPlinthTopFallback(float3 rayOriginMeters, float3 rayDirectionUnit, float startDistanceMeters,
                                         float exitDistanceMeters, float plinthRadiusMeters,
                                         out float hitDistanceMetersOut) {
    hitDistanceMetersOut = startDistanceMeters;
    if (rayDirectionUnit.y >= -1.0e-4) {
        return false;
    }
    const float planeDistance = -rayOriginMeters.y / rayDirectionUnit.y;
    if (planeDistance < startDistanceMeters || planeDistance > exitDistanceMeters) {
        return false;
    }
    const float3 planePoint = rayOriginMeters + rayDirectionUnit * planeDistance;
    if (length(planePoint.xz) > plinthRadiusMeters) {
        return false;
    }
    hitDistanceMetersOut = planeDistance;
    return true;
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
    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 rayDirectionUnit =
        computeCatalogCameraRayDirectionUnit(frameUniforms, threadIdentifier.xy, viewportWidth, viewportHeight);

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
        const uint volumeMode = frameUniforms.specimenConfiguration.w;
        const bool isLandform =
            volumeMode == catalogVolumeModeLandformStack || volumeMode == catalogVolumeModePrismaticColumns;
        const bool isPrismaticColumns = volumeMode == catalogVolumeModePrismaticColumns;
        const float voxelSizeMeters =
            (max(halfExtents.x, max(halfExtents.y, halfExtents.z)) * 2.0 + 2.0 * catalogVolumePaddingMeters) /
            float(catalogSpecimenVolumeDimension - 1u);
        const float maximumBakedStep = voxelSizeMeters * (isPrismaticColumns ? 0.85 : 0.60);
        const float bakedStepScale = isLandform ? (isPrismaticColumns ? 0.78 : 0.52) : 0.82;
        const float hitThresholdConeScale = isLandform ? 0.45 : 0.55;
        const float minimumHitThreshold = isLandform ? 0.0015 : min(voxelSizeMeters * 0.10, 0.0035);
        const float coneAnglePerPixel = (2.0 * verticalHalfTangent) / float(viewportHeight);
        float rayDistance = entryDistance;
        float previousDistance = entryDistance;
        bool hitSurface = false;
        bool hitPlinth = false;

        [loop]
        for (uint stepIndex = 0u; stepIndex < 192u; ++stepIndex) {
            if (rayDistance > exitDistance) {
                break;
            }
            const float3 samplePoint = rayOrigin + rayDirectionUnit * rayDistance;
            const float specimenDistance = sampleBakedSpecimenVolumeMeters(samplePoint);
            const float plinthDistance = evaluateStudioPlinthSignedDistanceMeters(samplePoint);
            const float nearestDistance = min(specimenDistance, plinthDistance);
            const float hitThreshold = max(rayDistance * coneAnglePerPixel * hitThresholdConeScale, minimumHitThreshold);
            if (nearestDistance <= hitThreshold) {
                float lowDistance = previousDistance;
                float highDistance = rayDistance;
                [loop]
                for (uint refineIndex = 0u; refineIndex < 5u; ++refineIndex) {
                    const float midpointDistance = 0.5 * (lowDistance + highDistance);
                    const float3 midpointMeters = rayOrigin + rayDirectionUnit * midpointDistance;
                    if (min(sampleBakedSpecimenVolumeMeters(midpointMeters),
                            evaluateStudioPlinthSignedDistanceMeters(midpointMeters)) <= 0.0) {
                        highDistance = midpointDistance;
                    } else {
                        lowDistance = midpointDistance;
                    }
                }
                rayDistance = highDistance;
                const float3 refinedPoint = rayOrigin + rayDirectionUnit * rayDistance;
                hitPlinth =
                    evaluateStudioPlinthSignedDistanceMeters(refinedPoint) < sampleBakedSpecimenVolumeMeters(refinedPoint);
                hitSurface = true;
                break;
            }
            previousDistance = rayDistance;
            const float rawStep = nearestDistance * bakedStepScale;
            const float boundedStep =
                (isLandform && nearestDistance < voxelSizeMeters * 3.5) ? min(rawStep, maximumBakedStep) : rawStep;
            rayDistance += max(boundedStep, hitThreshold);
        }

        if (hitSurface) {
            float3 hitPoint = rayOrigin + rayDirectionUnit * rayDistance;
            bool writeSpecimenSample = !hitPlinth;
            float3 specimenNormalUnit = float3(0.0, 1.0, 0.0);

            if (writeSpecimenSample && !isLandform) {
                CatalogPrimitiveEvaluation primitive;
                if (resolveBakedCatalogPrimitiveHitSurface(frameUniforms, geologicalUniforms, rayOrigin,
                                                           rayDirectionUnit, voxelSizeMeters, rayDistance, hitPoint,
                                                           primitive, specimenNormalUnit)) {
                    const float pixelConeRadius = max(rayDistance * coneAnglePerPixel, 0.0012);
                    const float normalDotView = dot(specimenNormalUnit, -rayDirectionUnit);
                    if (normalDotView < 0.06) {
                        specimenNormalUnit = normalize(specimenNormalUnit - rayDirectionUnit * (0.06 - normalDotView));
                    }
                    outputSample.surfaceSample = buildCatalogPrimitiveResolvedSurfaceSample(
                        frameUniforms, primitive, specimenNormalUnit, pixelConeRadius);
                } else {
                    writeSpecimenSample = false;
                    float fallbackDistance = rayDistance;
                    if (tryIntersectStudioPlinthTopFallback(rayOrigin, rayDirectionUnit, rayDistance, exitDistance,
                                                            plinthRadius, fallbackDistance)) {
                        hitPlinth = true;
                        rayDistance = fallbackDistance;
                        hitPoint = rayOrigin + rayDirectionUnit * rayDistance;
                    }
                }
            } else if (writeSpecimenSample) {
                specimenNormalUnit = computeFastNormalUnit(hitPoint, false, max(voxelSizeMeters * 0.65, 0.02));
                const float normalDotView = dot(specimenNormalUnit, -rayDirectionUnit);
                if (normalDotView < 0.06) {
                    specimenNormalUnit = normalize(specimenNormalUnit - rayDirectionUnit * (0.06 - normalDotView));
                }
            }

            if (writeSpecimenSample) {
                const float shadowVisibility =
                    evaluateFastSoftShadowVisibility(hitPoint, specimenNormalUnit, voxelSizeMeters);
                const float ambientOcclusion = evaluateFastAmbientOcclusion(hitPoint, specimenNormalUnit);
                outputSample.hitPointAndEyeDistanceMeters = float4(hitPoint, rayDistance);
                outputSample.geometricNormalAndLightingFactors = float4(
                    specimenNormalUnit, asfloat(packUnorm8x4Words(float4(shadowVisibility, ambientOcclusion, 0.5, 0.0))));
            } else if (hitPlinth) {
                const float pixelConeRadius = max(rayDistance * coneAnglePerPixel, 0.0012);
                const float3 plinthNormal =
                    computeFastNormalUnit(hitPoint, true, clamp(pixelConeRadius * 1.5, 0.002, 0.03));
                const float shadowVisibility = evaluateFastSoftShadowVisibility(hitPoint, plinthNormal, voxelSizeMeters);
                const float specimenGap = sampleBakedSpecimenVolumeMeters(hitPoint + float3(0.0, 0.02, 0.0));
                const float contactOcclusion =
                    lerp(0.42, 1.0, smoothstep(0.0, max(plinthRadius * 0.22, 0.35), specimenGap));
                outputSample.hitPointAndEyeDistanceMeters = float4(hitPoint, rayDistance);
                outputSample.geometricNormalAndLightingFactors = float4(
                    plinthNormal, asfloat(packUnorm8x4Words(float4(shadowVisibility, contactOcclusion, 1.0, 0.0))));
            }
        }
    }

    geometrySamples[pixelLinearIndex] = outputSample;
}
