// Pass 3 (Landform Analytical Surface Resolve): runs strictly on landform hit pixels (sky & plinth exit immediately),
// snapping onto the exact production VolumeStack zero-surface and resolving 4-tap cached normals + surface optics.

#include "CatalogTurntableLandforms.slang"

#ifdef DERIVEAN_DXIL
VolumeStackStratigraphyBuffer stratigraphyRecords : register(t0, space0);
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples : register(u0, space1);
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms : register(b0, space2);
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms : register(b1, space2);
#else
ConstantBuffer<CatalogTurntableFrameUniforms> frameUniforms;
ConstantBuffer<CatalogSpecimenGeologicalUniforms> geologicalUniforms;
VolumeStackStratigraphyBuffer stratigraphyRecords;
RWStructuredBuffer<CatalogTurntableGeometrySample> geometrySamples;
#endif

[numthreads(8, 8, 1)]
[shader("compute")]
void computeMain(uint3 threadIdentifier : SV_DispatchThreadID) {
    const uint viewportWidth = uint(max(frameUniforms.viewportOriginAndSizePixels.z, 1.0));
    const uint viewportHeight = uint(max(frameUniforms.viewportOriginAndSizePixels.w, 1.0));
    if (threadIdentifier.x >= viewportWidth || threadIdentifier.y >= viewportHeight) {
        return;
    }
    const uint pixelLinearIndex = threadIdentifier.y * viewportWidth + threadIdentifier.x;
    CatalogTurntableGeometrySample sample = geometrySamples[pixelLinearIndex];
    const float4 packedFactors = unpackUnorm8x4Words(asuint(sample.geometricNormalAndLightingFactors.w));
    // Only refine/resolve landform specimen hit pixels (hitKindCode ~ 0.5; sky = 0.0, plinth = 1.0).
    if (packedFactors.z < 0.25 || packedFactors.z > 0.75) {
        return;
    }

    const uint specimenKind = frameUniforms.specimenConfiguration.x;
    const float2 normalizedPosition = float2(
        ((float(threadIdentifier.x) + 0.5) / float(viewportWidth)) * 2.0 - 1.0,
        1.0 - ((float(threadIdentifier.y) + 0.5) / float(viewportHeight)) * 2.0);
    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 rayDirectionUnit = normalize(
        frameUniforms.cameraForwardAndExposureScale.xyz +
        frameUniforms.cameraRightScaledAndAspectRatio.xyz * normalizedPosition.x +
        frameUniforms.cameraUpScaledAndViewportHeightPixels.xyz * normalizedPosition.y);

    float rayDistanceMeters = sample.hitPointAndEyeDistanceMeters.w;
    const float pixelConeRadiusMeters =
        max(rayDistanceMeters * (2.0 * verticalHalfTangent) / float(viewportHeight), 0.0012);

    // Two bounded analytical snaps project the 128^3 trilinear hit onto the exact VolumeStack zero-isosurface.
    [loop]
    for (uint refineIndex = 0u; refineIndex < 2u; ++refineIndex) {
        const float3 probePoint = rayOrigin + rayDirectionUnit * rayDistanceMeters;
        const CatalogLandformMacroSample probeMacro = evaluateCatalogLandformMacroHeight(specimenKind, probePoint.xz);
        const float exactDistance = evaluateCatalogLandformSignedDistanceMeters(
            frameUniforms, geologicalUniforms, stratigraphyRecords, probeMacro, probePoint, pixelConeRadiusMeters);
        rayDistanceMeters += clamp(exactDistance * 0.55, -0.32, 0.32);
    }

    const float3 hitPointMeters = rayOrigin + rayDirectionUnit * rayDistanceMeters;
    const CatalogLandformMacroSample centerMacro = evaluateCatalogLandformMacroHeight(specimenKind, hitPointMeters.xz);
    const GpuColumnContextCell centerContext =
        buildLocalLandformColumnContext(geologicalUniforms.columnContext, centerMacro);

    StratigraphicHorizonSample centerHorizonSample;
    const VolumeStackTetrahedronCache centerCache = prepareVolumeStackTetrahedronCache(
        geologicalUniforms.grid, hitPointMeters, centerContext, geologicalUniforms.recipe, stratigraphyRecords, 0u,
        pixelConeRadiusMeters, 1.0, centerHorizonSample);

    const float epsilonMeters = clamp(rayDistanceMeters * 0.0012, 0.003, 0.032);
    static const float3 tetrahedronDirections[4] = {
        float3(1.0, -1.0, -1.0),
        float3(-1.0, -1.0, 1.0),
        float3(-1.0, 1.0, -1.0),
        float3(1.0, 1.0, 1.0),
    };
    const float3 boxCenter = frameUniforms.specimenCenterOffsetAndBaseElevation.xyz;
    const float3 boxHalfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;

    float3 rawGradient = float3(0.0, 0.0, 0.0);
    [loop]
    for (uint tapIndex = 0u; tapIndex < 4u; ++tapIndex) {
        const float3 offsetMeters = tetrahedronDirections[tapIndex] * epsilonMeters;
        const float3 tapPoint = hitPointMeters + offsetMeters;
        const CatalogLandformMacroSample tapMacro = evaluateCatalogLandformMacroHeight(specimenKind, tapPoint.xz);
        const GpuColumnContextCell tapContext =
            buildLocalLandformColumnContext(geologicalUniforms.columnContext, tapMacro);
        float tapVolumeDistance = evaluateVolumeStackSignedDistanceFromCenterCache(
            geologicalUniforms.grid, tapPoint, offsetMeters, centerCache, tapContext, geologicalUniforms.recipe,
            stratigraphyRecords, 0u, pixelConeRadiusMeters, 1.0, tapMacro.terrainGradientHorizontal);
        if (specimenKind == catalogSpecimenRockyRidgeArch) {
            tapVolumeDistance =
                polynomialSmoothMax(tapVolumeDistance, -evaluateCatalogNaturalArchApertureMeters(tapPoint), 0.48);
        }
        const float tapCutout = evaluateRoundedBoxSignedDistanceMeters(tapPoint - boxCenter, boxHalfExtents, 0.05);
        rawGradient += tetrahedronDirections[tapIndex] * polynomialSmoothMax(tapVolumeDistance, tapCutout, 0.035);
    }

    const float gradientLength = length(rawGradient);
    float3 normalUnit = gradientLength > 1.0e-6 ? (rawGradient / gradientLength) : float3(0.0, 1.0, 0.0);
    const float normalDotView = dot(normalUnit, -rayDirectionUnit);
    if (normalDotView < 0.02) {
        normalUnit = normalize(normalUnit - rayDirectionUnit * (0.02 - normalDotView));
    }

    const float centerCutout = evaluateRoundedBoxSignedDistanceMeters(hitPointMeters - boxCenter, boxHalfExtents, 0.05);
    GpuColumnContextCell opticalContext = centerContext;
    if (abs(centerCutout) < 0.10) {
        opticalContext.elevationAndWater.w = max(opticalContext.elevationAndWater.w, 1.6);
    }
    float unusedCenterDistance = 0.0;
    sample.surfaceSample = evaluateVolumeStackSurfaceSampleFromCenterCache(
        geologicalUniforms.grid, hitPointMeters, normalUnit, float3(0.0, 1.0, 0.0), pixelConeRadiusMeters, 0.0,
        opticalContext, geologicalUniforms.recipe, centerCache, centerHorizonSample, 1.0, unusedCenterDistance,
        visibilityChannelSparseSignedDistanceField, centerMacro.terrainGradientHorizontal);
    sample.hitPointAndEyeDistanceMeters = float4(hitPointMeters, rayDistanceMeters);
    sample.geometricNormalAndLightingFactors.xyz = normalUnit;
    geometrySamples[pixelLinearIndex] = sample;
}
