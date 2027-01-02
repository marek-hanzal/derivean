#include "contact-shadows/ContactShadowsCommon.slang"
#include "visibility-buffer/VisibilityBufferCommon.slang"
#include "world/CameraDisplayTransform.slang"

// Single-pass Reverse-Z Screen-Space Contact Shadows (8-step clip-space IGN-jittered raymarch toward sun) paired with
// 3-slice analytical solid-angle Bent Normals and horizon sky visibility (Jimenez et al. 2016; Klehm et al. 2011).
// Packs RGBA8_UNORM: .rg = octahedral bent normal, .b = screen-space sky visibility, .a = contact shadow visibility.
#ifdef DERIVEAN_DXIL
ByteAddressBuffer visibilityDepthBuffer : register(t0, space0);
ByteAddressBuffer resolvedSurfaceBuffer : register(t1, space0);
WTexture2D<half4> contactShadowBentNormalTexture : register(u0, space1);
ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame : register(b0, space2);
ConstantBuffer<ContactShadowsUniforms> contactUniforms : register(b1, space2);
#else
[[vk::binding(0, 2)]] ConstantBuffer<VisibilityCameraFrameUniforms> cameraFrame;
[[vk::binding(1, 2)]] ConstantBuffer<ContactShadowsUniforms> contactUniforms;
[[vk::binding(0, 0)]] StructuredBuffer<uint> visibilityDepthBuffer;
[[vk::binding(1, 0)]] StructuredBuffer<ResolvedSurfaceSample> resolvedSurfaceBuffer;
[[vk::binding(0, 1)]] WTexture2D<half4> contactShadowBentNormalTexture;
#endif

static const uint contactShadowStepCount = 8u;

uint loadContactVisibilityDepthBits(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return visibilityDepthBuffer.Load(pixelLinearIndex * 4u);
#else
    return visibilityDepthBuffer[pixelLinearIndex];
#endif
}

uint loadContactSurfaceNormalWord(uint pixelLinearIndex) {
#ifdef DERIVEAN_DXIL
    return resolvedSurfaceBuffer.Load(pixelLinearIndex * 32u);
#else
    return resolvedSurfaceBuffer[pixelLinearIndex].word0.x;
#endif
}

#include "contact-shadows/EvaluateBentNormalHorizon.slang"

float3 evaluateCenterEyeRelativeRay(uint2 pixelCoordinate) {
    const float2 viewportCoordinate =
        (float2(pixelCoordinate) + float2(0.5, 0.5) - cameraFrame.viewportOriginAndInverseSize.xy) *
        cameraFrame.viewportOriginAndInverseSize.zw;
    const float2 normalizedDevice = float2(viewportCoordinate.x * 2.0 - 1.0, 1.0 - viewportCoordinate.y * 2.0);
    return cameraFrame.viewLookAndNearPlaneMeters.xyz +
           cameraFrame.viewRightScaledAndFarPlaneMeters.xyz * normalizedDevice.x +
           cameraFrame.viewUpScaledAndReserved.xyz * normalizedDevice.y;
}

float evaluateContactShadowRaymarch(uint2 pixelCoordinate, float3 surfaceEyeRelative, float3 surfaceNormalUnit,
                                    float linearDepthMeters, uint targetWidthPixels, uint targetHeightPixels,
                                    uint viewportOriginX, uint viewportOriginY, uint viewportWidthPixels,
                                    uint viewportHeightPixels, float nearPlaneMeters, float farPlaneMeters) {
    const float fadeEndMeters = max(contactUniforms.sunDirectionAndFadeEndMeters.w, 4.0);
    const float distanceFade = 1.0 - smoothstep(fadeEndMeters * 0.65, fadeEndMeters, linearDepthMeters);
    const float sunHorizonFactor = saturate(contactUniforms.radialUpAndSunHorizonFactor.w);
    const float3 sunDirectionUnit = contactUniforms.sunDirectionAndFadeEndMeters.xyz;
    const float solarFacing = dot(surfaceNormalUnit, sunDirectionUnit);
    if (distanceFade <= 1.0e-3 || sunHorizonFactor <= 1.0e-3 || solarFacing <= 0.02) {
        return 1.0;
    }

    const float rayDistanceMeters =
        clamp(linearDepthMeters * contactUniforms.contactShadowParameters.x, 0.24, 2.8);
    const float normalBiasMeters = max(0.012, 0.0028 * linearDepthMeters);
    const float minimumDepthBiasMeters = max(0.010, 0.0025 * linearDepthMeters);
    const float maximumThicknessMeters =
        max(0.28, contactUniforms.contactShadowParameters.y * linearDepthMeters);
    const float stepJitter = evaluateInterleavedGradientNoise(float2(pixelCoordinate));
    const float3 rayOriginEyeRelative = surfaceEyeRelative + surfaceNormalUnit * normalBiasMeters;
    const float3 rayEndEyeRelative = rayOriginEyeRelative + sunDirectionUnit * rayDistanceMeters;

    // Project ray endpoints once and interpolate linearly in homogeneous clip space (perspective-exact, 4x less ALU).
    const float4 clipStart = mul(contactUniforms.viewProjection, float4(rayOriginEyeRelative, 1.0));
    const float4 clipEnd = mul(contactUniforms.viewProjection, float4(rayEndEyeRelative, 1.0));
    const float4 clipDelta = clipEnd - clipStart;
    const float inverseStepCount = 1.0 / float(contactShadowStepCount);

    float maximumOcclusion = 0.0;
    [unroll]
    for (uint stepIndex = 0u; stepIndex < contactShadowStepCount; ++stepIndex) {
        const float stepFraction = (float(stepIndex) + 0.35 + 0.65 * stepJitter) * inverseStepCount;
        const float4 clipPosition = clipStart + clipDelta * stepFraction;
        if (clipPosition.w <= nearPlaneMeters) {
            break;
        }
        const float inverseClipW = rcp(clipPosition.w);
        const float2 sampleNormalizedDevice = clipPosition.xy * inverseClipW;
        const float2 sampleViewportCoordinate =
            float2(sampleNormalizedDevice.x * 0.5 + 0.5, 0.5 - sampleNormalizedDevice.y * 0.5);
        if (sampleViewportCoordinate.x <= 0.0 || sampleViewportCoordinate.x >= 1.0 ||
            sampleViewportCoordinate.y <= 0.0 || sampleViewportCoordinate.y >= 1.0) {
            break;
        }
        const uint samplePixelX = min(
            viewportOriginX + uint(sampleViewportCoordinate.x * float(viewportWidthPixels)), targetWidthPixels - 1u);
        const uint samplePixelY = min(
            viewportOriginY + uint(sampleViewportCoordinate.y * float(viewportHeightPixels)), targetHeightPixels - 1u);
        const uint sampleDepthBits = loadContactVisibilityDepthBits(samplePixelY * targetWidthPixels + samplePixelX);
        if (sampleDepthBits == 0u) {
            continue;
        }
        const float sceneLinearDepthMeters =
            convertVisibilityDepthToLinearMeters(asfloat(sampleDepthBits), nearPlaneMeters, farPlaneMeters);
        const float depthDeltaMeters = clipPosition.w - sceneLinearDepthMeters;
        if (depthDeltaMeters > minimumDepthBiasMeters && depthDeltaMeters < maximumThicknessMeters) {
            const float entryWeight =
                smoothstep(minimumDepthBiasMeters, minimumDepthBiasMeters * 2.2, depthDeltaMeters);
            const float thicknessWeight =
                1.0 - smoothstep(maximumThicknessMeters * 0.65, maximumThicknessMeters, depthDeltaMeters);
            const float endTaper = 1.0 - smoothstep(0.75, 1.0, stepFraction);
            const float edgeMargin =
                min(min(sampleViewportCoordinate.x, 1.0 - sampleViewportCoordinate.x),
                    min(sampleViewportCoordinate.y, 1.0 - sampleViewportCoordinate.y));
            const float edgeFade = smoothstep(0.0, 0.04, edgeMargin);
            maximumOcclusion = max(maximumOcclusion, entryWeight * thicknessWeight * endTaper * edgeFade);
        }
    }
    return 1.0 - saturate(maximumOcclusion) * distanceFade * sunHorizonFactor;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint targetWidthPixels = cameraFrame.targetAndViewportDimensions.x;
    const uint targetHeightPixels = cameraFrame.targetAndViewportDimensions.y;
    const uint viewportOriginX = cameraFrame.targetAndViewportDimensions.z;
    const uint viewportOriginY = cameraFrame.targetAndViewportDimensions.w;
    const uint viewportWidthPixels = cameraFrame.viewportExtentAndReserved.x;
    const uint viewportHeightPixels = cameraFrame.viewportExtentAndReserved.y;

    if (threadIdentifier.x >= viewportWidthPixels || threadIdentifier.y >= viewportHeightPixels) {
        return;
    }
    const uint2 pixelCoordinate = uint2(viewportOriginX + threadIdentifier.x, viewportOriginY + threadIdentifier.y);
    if (pixelCoordinate.x >= targetWidthPixels || pixelCoordinate.y >= targetHeightPixels) {
        return;
    }

    const uint pixelLinearIndex = pixelCoordinate.y * targetWidthPixels + pixelCoordinate.x;
    const uint depthBits = loadContactVisibilityDepthBits(pixelLinearIndex);
    if (depthBits == 0u) {
        contactShadowBentNormalTexture.Store(pixelCoordinate, half4(0.5h, 0.5h, 1.0h, 1.0h));
        return;
    }

    const float nearPlaneMeters = cameraFrame.viewLookAndNearPlaneMeters.w;
    const float farPlaneMeters = cameraFrame.viewRightScaledAndFarPlaneMeters.w;
    const float linearDepthMeters =
        convertVisibilityDepthToLinearMeters(asfloat(depthBits), nearPlaneMeters, farPlaneMeters);
    const float3 centerEyeRay = evaluateCenterEyeRelativeRay(pixelCoordinate);
    const float3 surfaceEyeRelative = centerEyeRay * linearDepthMeters;
    const float3 surfaceNormalUnit = unpackOctahedralUnitNormalSnorm16(loadContactSurfaceNormalWord(pixelLinearIndex));

    const uint enabledFlags = uint(round(max(contactUniforms.contactShadowParameters.w, 0.0)));
    float contactShadowVisibility = 1.0;
    if ((enabledFlags & 1u) != 0u) {
        contactShadowVisibility = evaluateContactShadowRaymarch(
            pixelCoordinate, surfaceEyeRelative, surfaceNormalUnit, linearDepthMeters, targetWidthPixels,
            targetHeightPixels, viewportOriginX, viewportOriginY, viewportWidthPixels, viewportHeightPixels,
            nearPlaneMeters, farPlaneMeters);
    }

    float3 bentNormalUnit = surfaceNormalUnit;
    float skyVisibility = 1.0;
    if ((enabledFlags & 2u) != 0u) {
        evaluateBentNormalAndSkyVisibility(pixelCoordinate, centerEyeRay, surfaceEyeRelative, surfaceNormalUnit,
                                           linearDepthMeters, targetWidthPixels, targetHeightPixels, viewportOriginX,
                                           viewportOriginY, viewportWidthPixels, viewportHeightPixels, nearPlaneMeters,
                                           farPlaneMeters, bentNormalUnit, skyVisibility);
    }

    const float2 packedBentNormal = encodeOctahedralNormalUnorm2(bentNormalUnit);
    contactShadowBentNormalTexture.Store(
        pixelCoordinate, half4(half(packedBentNormal.x), half(packedBentNormal.y), half(skyVisibility),
                               half(contactShadowVisibility)));
}
