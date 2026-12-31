// Cohesive Pass 3b (287 lines): Unified Hybrid Sharp Prismatic Column Visibility Resolve + Studio Plinth.
// resolves hardware-rasterized 5-7-sided cooling columns (Reverse-Z D32_FLOAT + R32G32_UINT visibility buffer) and the
// analytical studio turntable plinth into CatalogTurntableGeometrySample in ONE write-only compute pass (zero wasted
// 3D SDF raymarch on occluded pixels), applying 3x3 PCF polygonal directional shadows and shared
// PrismaticColumnMeshletOptics for ONE unified Deferred PBR/Clay Shade pass at 120-300+ FPS (even 2880x1800 Retina).
#include "prismatic-meshlets/PrismaticColumnMeshletOptics.slang"
#include "CatalogPrismaticColumnsShared.slang"
#include "CatalogTurntableGeologicalSchema.slang"

#ifdef DERIVEAN_DXIL
Sampler2D visibilityDepthTexture : register(t0, space0) : register(s0, space0);
Sampler2D shadowDepthTexture : register(t1, space0) : register(s1, space0);
Texture2D<uint2> visibilityPayloadTexture : register(t2, space0);
ByteAddressBuffer prismaticVertices : register(t3, space0);
ByteAddressBuffer prismaticLocalIndices : register(t4, space0);
ByteAddressBuffer prismaticInstances : register(t5, space0);
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples : register(u0, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms : register(b2, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
ConstantBuffer<CatalogPrismaticColumnsUniforms> prismaticUniforms;
StructuredBuffer<PrismaticColumnMeshletVertex> prismaticVertices;
StructuredBuffer<uint> prismaticLocalIndices;
StructuredBuffer<PrismaticColumnInstanceRecord> prismaticInstances;
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples;
Sampler2D visibilityDepthTexture;
Sampler2D shadowDepthTexture;
Texture2D<uint2> visibilityPayloadTexture;
#endif

PrismaticColumnMeshletVertex loadCatalogResolveVertex(uint linearVertexIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticVertices.Load<PrismaticColumnMeshletVertex>(linearVertexIndex * 16u);
#else
    return prismaticVertices[linearVertexIndex];
#endif
}

PrismaticColumnInstanceRecord loadCatalogResolveInstance(uint instanceIndex) {
#ifdef DERIVEAN_DXIL
    return prismaticInstances.Load<PrismaticColumnInstanceRecord>(instanceIndex * 64u);
#else
    return prismaticInstances[instanceIndex];
#endif
}

uint loadCatalogResolveLocalIndex(uint indexOffset) {
    const uint wordIndex = indexOffset >> 1u;
#ifdef DERIVEAN_DXIL
    const uint packedWord = prismaticLocalIndices.Load(wordIndex * 4u);
#else
    const uint packedWord = prismaticLocalIndices[wordIndex];
#endif
    return (indexOffset & 1u) != 0u ? (packedWord >> 16u) : (packedWord & 0xFFFFu);
}

float evaluateCatalogPrismaticShadowFiltered(float3 worldPointMeters, float3 surfaceNormalUnit) {
    const float3 sunDirectionUnit = frameUniforms.sunDirectionAndElevationSine.xyz;
    const float normalDotSun = dot(surfaceNormalUnit, sunDirectionUnit);
    if (normalDotSun <= 0.0) {
        return 0.0;
    }
    const float baseDepthBias = prismaticUniforms.shadowParametersAndNearPlane.x;
    const float normalBiasMeters = prismaticUniforms.shadowParametersAndNearPlane.y;
    const float mapResolution = max(prismaticUniforms.shadowParametersAndNearPlane.z, 256.0);
    const float slopeScaledBias = baseDepthBias * lerp(2.2, 1.0, saturate(normalDotSun));
    const float3 biasedWorldPoint =
        worldPointMeters + surfaceNormalUnit * (normalBiasMeters * lerp(1.6, 0.75, saturate(normalDotSun))) +
        sunDirectionUnit * 0.015;
    const float4 shadowClip = mul(prismaticUniforms.shadowViewProjection, float4(biasedWorldPoint, 1.0));
    if (shadowClip.w <= 1.0e-5) {
        return 1.0;
    }
    const float3 shadowNormalized = shadowClip.xyz / shadowClip.w;
    const float2 shadowTextureCoordinates = float2(shadowNormalized.x * 0.5 + 0.5, 0.5 - shadowNormalized.y * 0.5);
    if (shadowTextureCoordinates.x <= 0.002 || shadowTextureCoordinates.x >= 0.998 ||
        shadowTextureCoordinates.y <= 0.002 || shadowTextureCoordinates.y >= 0.998 ||
        shadowNormalized.z <= 0.0 || shadowNormalized.z >= 1.0) {
        return 1.0;
    }
    const float texelStep = 1.0 / mapResolution;
    const float referenceDepth = shadowNormalized.z - slopeScaledBias;
    float litWeight = 0.0;
    [unroll]
    for (int offsetY = -1; offsetY <= 1; ++offsetY) {
        [unroll]
        for (int offsetX = -1; offsetX <= 1; ++offsetX) {
            const float sampledDepth = shadowDepthTexture.SampleLevel(
                shadowTextureCoordinates + float2(float(offsetX), float(offsetY)) * texelStep, 0.0).r;
            litWeight += (referenceDepth <= sampledDepth) ? 1.0 : 0.0;
        }
    }
    return litWeight * (1.0 / 9.0);
}

// Analytical world-space ray-triangle barycentric solver (zero ddx/ddy, immune to grazing silhouette quad bleed).
float3 computeCatalogTriangleBarycentrics(float3 vertexZero, float3 vertexOne, float3 vertexTwo,
                                          float3 rayOriginMeters, float3 rayDirectionUnit,
                                          float fallbackRayDistanceMeters) {
    const float3 edgeOne = vertexOne - vertexZero;
    const float3 edgeTwo = vertexTwo - vertexZero;
    const float3 geometricNormal = cross(edgeOne, edgeTwo);
    const float normalLengthSquared = dot(geometricNormal, geometricNormal);
    if (normalLengthSquared <= 1.0e-18) {
        return float3(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
    }
    const float rayDotNormal = dot(rayDirectionUnit, geometricNormal);
    float resolvedDistance = fallbackRayDistanceMeters;
    if (abs(rayDotNormal) > 1.0e-6 * sqrt(normalLengthSquared)) {
        const float analyticalDistance = dot(vertexZero - rayOriginMeters, geometricNormal) / rayDotNormal;
        if (analyticalDistance > 0.0 &&
            abs(analyticalDistance - fallbackRayDistanceMeters) <= 0.35 * max(fallbackRayDistanceMeters, 1.0)) {
            resolvedDistance = analyticalDistance;
        }
    }
    const float3 relativeHit = (rayOriginMeters + rayDirectionUnit * resolvedDistance) - vertexZero;
    const float inverseNormalLengthSquared = 1.0 / normalLengthSquared;
    const float barycentricWeightOne =
        dot(relativeHit, cross(edgeTwo, geometricNormal) * inverseNormalLengthSquared);
    const float barycentricWeightTwo =
        dot(relativeHit, cross(geometricNormal, edgeOne) * inverseNormalLengthSquared);
    const float3 clampedWeights =
        saturate(float3(1.0 - barycentricWeightOne - barycentricWeightTwo, barycentricWeightOne, barycentricWeightTwo));
    const float weightSum = clampedWeights.x + clampedWeights.y + clampedWeights.z;
    return weightSum > 1.0e-6 ? (clampedWeights / weightSum) : float3(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
}

float evaluateCatalogPlinthDistanceMeters(float3 pointMeters, float plinthRadius, float plinthHalfThickness,
                                          float bevelRadius) {
    return evaluateCylinderSignedDistanceMeters(
        pointMeters - float3(0.0, -plinthHalfThickness, 0.0), plinthRadius, plinthHalfThickness, bevelRadius);
}

bool tryTraceAnalyticalCatalogPlinth(float3 rayOrigin, float3 rayDirectionUnit, float plinthRadius,
                                     out float hitDistanceMetersOut, out float3 hitNormalUnitOut) {
    hitDistanceMetersOut = 0.0;
    hitNormalUnitOut = float3(0.0, 1.0, 0.0);
    const float plinthHalfThickness = clamp(plinthRadius * 0.045, 0.08, 0.55);
    const float bevelRadius = clamp(plinthHalfThickness * 0.25, 0.015, 0.12);
    const float3 boxMinimum = float3(-plinthRadius - 0.08, -plinthHalfThickness * 2.0 - 0.08, -plinthRadius - 0.08);
    const float3 boxMaximum = float3(plinthRadius + 0.08, 0.08, plinthRadius + 0.08);
    float entryDistance = 0.0;
    float exitDistance = 0.0;
    if (!intersectCatalogBoundingBox(rayOrigin, rayDirectionUnit, boxMinimum, boxMaximum, entryDistance, exitDistance)) {
        return false;
    }

    float rayDistance = entryDistance;
    bool hit = false;
    [loop]
    for (uint stepIndex = 0u; stepIndex < 32u; ++stepIndex) {
        if (rayDistance > exitDistance) {
            break;
        }
        const float distance = evaluateCatalogPlinthDistanceMeters(
            rayOrigin + rayDirectionUnit * rayDistance, plinthRadius, plinthHalfThickness, bevelRadius);
        if (distance <= 0.0015) {
            hit = true;
            break;
        }
        rayDistance += max(distance * 0.90, 0.0015);
    }
    if (!hit) {
        return false;
    }
    hitDistanceMetersOut = rayDistance;
    const float3 hitPoint = rayOrigin + rayDirectionUnit * rayDistance;
    const float epsilon = 0.004;
    const float3 gradient = float3(
        evaluateCatalogPlinthDistanceMeters(hitPoint + float3(epsilon, 0.0, 0.0), plinthRadius, plinthHalfThickness, bevelRadius) -
            evaluateCatalogPlinthDistanceMeters(hitPoint - float3(epsilon, 0.0, 0.0), plinthRadius, plinthHalfThickness, bevelRadius),
        evaluateCatalogPlinthDistanceMeters(hitPoint + float3(0.0, epsilon, 0.0), plinthRadius, plinthHalfThickness, bevelRadius) -
            evaluateCatalogPlinthDistanceMeters(hitPoint - float3(0.0, epsilon, 0.0), plinthRadius, plinthHalfThickness, bevelRadius),
        evaluateCatalogPlinthDistanceMeters(hitPoint + float3(0.0, 0.0, epsilon), plinthRadius, plinthHalfThickness, bevelRadius) -
            evaluateCatalogPlinthDistanceMeters(hitPoint - float3(0.0, 0.0, epsilon), plinthRadius, plinthHalfThickness, bevelRadius));
    const float gradientLength = length(gradient);
    hitNormalUnitOut = gradientLength > 1.0e-6 ? (gradient / gradientLength) : float3(0.0, 1.0, 0.0);
    return true;
}

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    uint viewportWidth = 0u;
    uint viewportHeight = 0u;
    uint pixelLinearIndex = 0u;
    if (!tryComputeCatalogViewportPixelIndex(frameUniforms, threadIdentifier.xy, viewportWidth, viewportHeight,
                                             pixelLinearIndex)) {
        return;
    }

    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float3 rayDirectionUnit =
        computeCatalogCameraRayDirectionUnit(frameUniforms, threadIdentifier.xy, viewportWidth, viewportHeight);
    const float3 cameraForwardUnit = frameUniforms.cameraForwardAndExposureScale.xyz;

    const uint2 visibilityPayload = visibilityPayloadTexture.Load(int3(int2(threadIdentifier.xy), 0));
    const float2 normalizedTextureCoordinates =
        (float2(threadIdentifier.xy) + float2(0.5, 0.5)) / float2(float(viewportWidth), float(viewportHeight));
    const float hardwareDepth = max(visibilityDepthTexture.SampleLevel(normalizedTextureCoordinates, 0.0).r, 0.0);

    CatalogTurntableGeometrySample sample;
    sample.surfaceSample.word0 = uint4(0u, 0u, 0u, 0u);
    sample.surfaceSample.word1 = uint4(0u, 0u, 0u, 0u);
    sample.hitPointAndEyeDistanceMeters = float4(rayDirectionUnit, 0.0);
    sample.geometricNormalAndLightingFactors =
        float4(0.0, 1.0, 0.0, asfloat(packUnorm8x4Words(float4(1.0, 1.0, 0.0, 0.0))));

    if (visibilityPayload.x != 0u && hardwareDepth > 1.0e-7) {
        const float nearPlaneMeters = max(prismaticUniforms.shadowParametersAndNearPlane.w, 0.01);
        const float viewForwardMeters = nearPlaneMeters / hardwareDepth;
        const float rayCosineForward = max(dot(rayDirectionUnit, cameraForwardUnit), 1.0e-4);
        const float meshletRayDistanceMeters = viewForwardMeters / rayCosineForward;

        const uint columnInstanceIndex = visibilityPayload.x - 1u;
        const uint localTriangleIndex = min(visibilityPayload.y, prismaticColumnTotalTriangleCount - 1u);
        const uint baseIndex = localTriangleIndex * 3u;
        const uint localIndex0 = loadCatalogResolveLocalIndex(baseIndex + 0u);
        const uint localIndex1 = loadCatalogResolveLocalIndex(baseIndex + 1u);
        const uint localIndex2 = loadCatalogResolveLocalIndex(baseIndex + 2u);

        const uint baseVertex = columnInstanceIndex * prismaticColumnTotalVertexCount;
        const PrismaticColumnMeshletVertex vertex0 = loadCatalogResolveVertex(baseVertex + localIndex0);
        const PrismaticColumnMeshletVertex vertex1 = loadCatalogResolveVertex(baseVertex + localIndex1);
        const PrismaticColumnMeshletVertex vertex2 = loadCatalogResolveVertex(baseVertex + localIndex2);

        const float3 barycentricWeights = computeCatalogTriangleBarycentrics(
            vertex0.chartPositionAndCreviceMask.xyz, vertex1.chartPositionAndCreviceMask.xyz,
            vertex2.chartPositionAndCreviceMask.xyz, rayOrigin, rayDirectionUnit, meshletRayDistanceMeters);
        const PrismaticColumnResolvedTriangleGeometry triangleGeometry =
            evaluatePrismaticColumnTriangleGeometry(vertex0, vertex1, vertex2, barycentricWeights, rayDirectionUnit);

        const float3 hitPointMeters = triangleGeometry.hitChartPointMeters;
        const float3 normalUnit = triangleGeometry.geometricChartNormalUnit;
        const float eyeDistanceMeters = max(length(hitPointMeters - rayOrigin), 1.0e-3);
        const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
        const float pixelConeRadiusMeters =
            max(eyeDistanceMeters * (2.0 * verticalHalfTangent) / float(viewportHeight), 0.0010);

        const PrismaticColumnInstanceRecord instanceRecord = loadCatalogResolveInstance(columnInstanceIndex);
        const uint planetSeed = uint(geologicalUniforms.grid.anchorWorldWholeMetersAndSeedLow.w) ^
                                asuint(geologicalUniforms.grid.anchorWorldFractionAndSeedHigh.w);
        const float wetness = saturate(frameUniforms.sunIrradianceOverPiAndWetness.w);

        const ResolvedSurfaceSample surfaceSample = packPrismaticColumnResolvedSurfaceSample(
            instanceRecord, hitPointMeters, normalUnit, float3(0.0, 1.0, 0.0), triangleGeometry.creviceMask,
            pixelConeRadiusMeters, wetness, 288.15, planetSeed, visibilityChannelProceduralArchetypeMeshlet);

        // Crisp 3x3 PCF directional shadow from sharp polygonal columns + smooth enclosure & crevice ambient occlusion.
        const float shadowVisibility = evaluateCatalogPrismaticShadowFiltered(hitPointMeters, normalUnit);
        const CatalogLandformMacroSample localEnvelope =
            evaluateCatalogLandformMacroHeight(catalogSpecimenPrismaticColumnCluster, hitPointMeters.xz);
        const float heightAboveEnvelope = hitPointMeters.y - localEnvelope.solidBedElevationMeters;
        const float canopySkyFactor = lerp(0.76, 1.0, smoothstep(-2.4, 0.55, heightAboveEnvelope));
        const float plinthContactFactor = lerp(0.62, 1.0, smoothstep(0.0, 1.15, hitPointMeters.y));
        const float creviceFactor = lerp(1.0, 0.40, triangleGeometry.creviceMask);
        const float ambientOcclusion = clamp(canopySkyFactor * plinthContactFactor * creviceFactor, 0.28, 1.0);

        sample.surfaceSample = surfaceSample;
        sample.hitPointAndEyeDistanceMeters = float4(hitPointMeters, eyeDistanceMeters);
        sample.geometricNormalAndLightingFactors = float4(
            normalUnit, asfloat(packUnorm8x4Words(float4(shadowVisibility, ambientOcclusion, 0.5, 0.0))));
        geometrySamples[pixelLinearIndex] = sample;
        return;
    }

    // Background / analytical studio turntable plinth with sharp polygonal column shadows and contact occlusion.
    const float plinthRadius = frameUniforms.skyZenithIrradianceAndPlinthRadius.w;
    float plinthDistanceMeters = 0.0;
    float3 plinthNormalUnit = float3(0.0, 1.0, 0.0);
    if (tryTraceAnalyticalCatalogPlinth(rayOrigin, rayDirectionUnit, plinthRadius, plinthDistanceMeters,
                                        plinthNormalUnit)) {
        const float3 plinthPoint = rayOrigin + rayDirectionUnit * plinthDistanceMeters;
        const float shadowVisibility = evaluateCatalogPrismaticShadowFiltered(plinthPoint, plinthNormalUnit);
        const float2 shifted = plinthPoint.xz - float2(-0.55, -0.35);
        const float radialOutsideCluster = max(length(float2(shifted.x / 10.7, shifted.y / 10.1)) - 1.0, 0.0) * 10.4;
        const float contactOcclusion = lerp(0.46, 1.0, smoothstep(0.0, 2.4, radialOutsideCluster));
        sample.hitPointAndEyeDistanceMeters = float4(plinthPoint, plinthDistanceMeters);
        sample.geometricNormalAndLightingFactors = float4(
            plinthNormalUnit, asfloat(packUnorm8x4Words(float4(shadowVisibility, contactOcclusion, 1.0, 0.0))));
    }

    geometrySamples[pixelLinearIndex] = sample;
}
