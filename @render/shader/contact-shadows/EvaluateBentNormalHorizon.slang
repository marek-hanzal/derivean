#pragma once

// Analytical 3-slice (6-direction) cosine-weighted solid-angle Bent Normals and screen-space sky visibility
// evaluator (Jimenez et al. 2016; Klehm et al. 2011; docs/credits.md). Included by
// ComputeContactShadowsAndBentNormals.comp.slang which supplies loadContactVisibilityDepthBits, cameraFrame, and
// contactUniforms.

static const uint bentNormalSliceCount = 3u;
static const float bentNormalPi = 3.14159265;

float sampleBentNormalHorizonCosine(int2 samplePixel, int2 centerPixel, float3 centerEyeRay, float3 rayStepPerPixelX,
                                    float3 rayStepPerPixelY, float3 surfaceEyeRelative, float3 surfaceNormalUnit,
                                    uint targetWidthPixels, float nearPlaneMeters, float farPlaneMeters,
                                    float inverseRadiusSquared) {
    const uint sampleDepthBits =
        loadContactVisibilityDepthBits(uint(samplePixel.y) * targetWidthPixels + uint(samplePixel.x));
    if (sampleDepthBits == 0u) {
        return 0.0;
    }
    const float sampleLinearDepth =
        convertVisibilityDepthToLinearMeters(asfloat(sampleDepthBits), nearPlaneMeters, farPlaneMeters);
    const float2 pixelDelta = float2(samplePixel - centerPixel);
    const float3 sampleEyeRay = centerEyeRay + rayStepPerPixelX * pixelDelta.x + rayStepPerPixelY * pixelDelta.y;
    const float3 deltaVector = sampleEyeRay * sampleLinearDepth - surfaceEyeRelative;
    const float distanceSquared = dot(deltaVector, deltaVector);
    if (distanceSquared <= 1.0e-6) {
        return 0.0;
    }
    const float distanceFalloff = saturate(1.0 - distanceSquared * inverseRadiusSquared);
    const float rawCosine =
        max(dot(deltaVector * rsqrt(distanceSquared), surfaceNormalUnit) - 0.06, 0.0) * (1.0 / 0.94);
    return saturate(rawCosine) * distanceFalloff;
}

void evaluateBentNormalAndSkyVisibility(uint2 pixelCoordinate, float3 centerEyeRay, float3 surfaceEyeRelative,
                                        float3 surfaceNormalUnit, float linearDepthMeters, uint targetWidthPixels,
                                        uint targetHeightPixels, uint viewportOriginX, uint viewportOriginY,
                                        uint viewportWidthPixels, uint viewportHeightPixels, float nearPlaneMeters,
                                        float farPlaneMeters, out float3 bentNormalUnitOut,
                                        out float skyVisibilityOut) {
    bentNormalUnitOut = surfaceNormalUnit;
    skyVisibilityOut = 1.0;

    const float fadeEndMeters = max(contactUniforms.sunDirectionAndFadeEndMeters.w, 4.0);
    const float distanceFade = 1.0 - smoothstep(fadeEndMeters * 0.70, fadeEndMeters * 1.15, linearDepthMeters);
    if (distanceFade <= 1.0e-3) {
        return;
    }

    const float worldRadiusMeters = max(contactUniforms.contactShadowParameters.z, 0.35);
    const float inverseRadiusSquared = 1.0 / (worldRadiusMeters * worldRadiusMeters * 2.25);
    const float tangentHalfVertical = max(length(cameraFrame.viewUpScaledAndReserved.xyz), 0.1);
    const float focalLengthPixels = 0.5 * float(viewportHeightPixels) / tangentHalfVertical;
    const float screenRadiusPixels =
        clamp((worldRadiusMeters * focalLengthPixels) / max(linearDepthMeters, 0.25), 4.0, 24.0);

    const float3 rayStepPerPixelX =
        cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * (2.0 * cameraFrame.viewportOriginAndInverseSize.z);
    const float3 rayStepPerPixelY =
        cameraFrame.viewUpScaledAndReserved.xyz * (-2.0 * cameraFrame.viewportOriginAndInverseSize.w);
    const float3 cameraRightUnit = normalize(cameraFrame.viewRightScaledAndFarPlaneMeters.xyz);
    const float3 cameraUpUnit = normalize(cameraFrame.viewUpScaledAndReserved.xyz);
    const float baseAngle =
        (bentNormalPi / float(bentNormalSliceCount)) *
        evaluateInterleavedGradientNoise(float2(pixelCoordinate) + float2(7.0, 13.0));
    const float radialJitter = evaluateInterleavedGradientNoise(float2(pixelCoordinate) + float2(19.0, 3.0));

    const int2 centerPixel = int2(pixelCoordinate);
    const int2 minimumPixel = int2(int(viewportOriginX), int(viewportOriginY));
    const int2 maximumPixel = int2(int(min(viewportOriginX + viewportWidthPixels, targetWidthPixels) - 1u),
                                   int(min(viewportOriginY + viewportHeightPixels, targetHeightPixels) - 1u));

    float skyVisibilitySum = 0.0;
    float3 bentNormalSum = float3(0.0, 0.0, 0.0);
    const float stepRadii[2] = {
        screenRadiusPixels * (0.34 + 0.16 * radialJitter),
        screenRadiusPixels * (0.74 + 0.26 * radialJitter),
    };

    [unroll]
    for (uint sliceIndex = 0u; sliceIndex < bentNormalSliceCount; ++sliceIndex) {
        const float sliceAngle = baseAngle + float(sliceIndex) * (bentNormalPi / float(bentNormalSliceCount));
        const float2 sliceDirectionPixels = float2(cos(sliceAngle), sin(sliceAngle));
        const float3 screenSliceWorld =
            cameraRightUnit * sliceDirectionPixels.x - cameraUpUnit * sliceDirectionPixels.y;
        const float3 projectedTangent =
            screenSliceWorld - surfaceNormalUnit * dot(screenSliceWorld, surfaceNormalUnit);
        const float projectedTangentLength = length(projectedTangent);
        const float3 sliceTangentUnit =
            projectedTangentLength > 1.0e-5 ? (projectedTangent / projectedTangentLength) : float3(0.0, 0.0, 0.0);

        float maximumCosinePositive = 0.0;
        float maximumCosineNegative = 0.0;

        [unroll]
        for (uint stepIndex = 0u; stepIndex < 2u; ++stepIndex) {
            const float2 pixelOffset = sliceDirectionPixels * stepRadii[stepIndex];
            const int2 positivePixel = clamp(int2(round(float2(pixelCoordinate) + pixelOffset)), minimumPixel, maximumPixel);
            const int2 negativePixel = clamp(int2(round(float2(pixelCoordinate) - pixelOffset)), minimumPixel, maximumPixel);
            maximumCosinePositive = max(
                maximumCosinePositive,
                sampleBentNormalHorizonCosine(positivePixel, centerPixel, centerEyeRay, rayStepPerPixelX,
                                              rayStepPerPixelY, surfaceEyeRelative, surfaceNormalUnit,
                                              targetWidthPixels, nearPlaneMeters, farPlaneMeters,
                                              inverseRadiusSquared));
            maximumCosineNegative = max(
                maximumCosineNegative,
                sampleBentNormalHorizonCosine(negativePixel, centerPixel, centerEyeRay, rayStepPerPixelX,
                                              rayStepPerPixelY, surfaceEyeRelative, surfaceNormalUnit,
                                              targetWidthPixels, nearPlaneMeters, farPlaneMeters,
                                              inverseRadiusSquared));
        }

        const float sinePositive = sqrt(max(1.0 - maximumCosinePositive * maximumCosinePositive, 0.0));
        const float sineNegative = sqrt(max(1.0 - maximumCosineNegative * maximumCosineNegative, 0.0));
        skyVisibilitySum += 0.5 * (sinePositive * sinePositive + sineNegative * sineNegative);

        const float normalWeight =
            (2.0 - maximumCosinePositive * maximumCosinePositive * maximumCosinePositive -
             maximumCosineNegative * maximumCosineNegative * maximumCosineNegative) *
            (1.0 / 3.0);
        const float tangentWeight =
            (sinePositive * sinePositive * sinePositive - sineNegative * sineNegative * sineNegative) * (1.0 / 3.0);
        bentNormalSum += surfaceNormalUnit * normalWeight + sliceTangentUnit * tangentWeight;
    }

    const float rawSkyVisibility = saturate(skyVisibilitySum * (1.0 / float(bentNormalSliceCount)));
    const float bentLength = length(bentNormalSum);
    const float3 rawBentNormal = bentLength > 1.0e-5 ? (bentNormalSum / bentLength) : surfaceNormalUnit;
    bentNormalUnitOut = normalize(lerp(surfaceNormalUnit, rawBentNormal, distanceFade));
    skyVisibilityOut = lerp(1.0, rawSkyVisibility, distanceFade);
}
