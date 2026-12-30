// Pass 3 (Landform Analytical Surface Resolve): runs strictly on landform hit pixels (sky & plinth exit immediately),
// aligning filter width with the 128^3 baked volume, guarding snap convergence against trilinear lip halos, and
// resolving production 4-tap cached VolumeStack normals + surface optics with coarse-normal fallback on grazing lips.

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
    const float3 rayOrigin = frameUniforms.cameraOriginAndVerticalHalfTangent.xyz;
    const float verticalHalfTangent = frameUniforms.cameraOriginAndVerticalHalfTangent.w;
    const float3 rayDirectionUnit =
        computeCatalogCameraRayDirectionUnit(frameUniforms, threadIdentifier.xy, viewportWidth, viewportHeight);

    const float coarseDistanceMeters = sample.hitPointAndEyeDistanceMeters.w;
    const float3 coarseNormalRaw = sample.geometricNormalAndLightingFactors.xyz;
    const float3 coarseNormalUnit =
        length(coarseNormalRaw) > 1.0e-5 ? normalize(coarseNormalRaw) : float3(0.0, 1.0, 0.0);
    const float pixelConeRadiusMeters =
        max(coarseDistanceMeters * (2.0 * verticalHalfTangent) / float(viewportHeight), 0.0012);
    const float volumeFilterWidthMeters = computeCatalogVolumeFilterWidthMeters(frameUniforms);
    const float effectiveFilterWidthMeters = max(pixelConeRadiusMeters, volumeFilterWidthMeters);
    const float maximumSnapStepMeters = max(volumeFilterWidthMeters * 2.5, 0.24);
    const float convergenceToleranceMeters = max(volumeFilterWidthMeters * 0.55, 0.045);
    const float maximumSnapDriftMeters = max(volumeFilterWidthMeters * 5.0, 0.65);

    // Guarded analytical snap onto the exact VolumeStack zero-isosurface using the same filter width as Pass 1 bake.
    float candidateDistanceMeters = coarseDistanceMeters;
    float finalExactDistance = 0.0;
    [loop]
    for (uint refineIndex = 0u; refineIndex < 3u; ++refineIndex) {
        const float3 probePoint = rayOrigin + rayDirectionUnit * candidateDistanceMeters;
        const CatalogLandformMacroSample probeMacro = evaluateCatalogLandformMacroHeight(specimenKind, probePoint.xz);
        finalExactDistance = evaluateCatalogLandformSignedDistanceMeters(
            frameUniforms, geologicalUniforms, stratigraphyRecords, probeMacro, probePoint, effectiveFilterWidthMeters);
        if (abs(finalExactDistance) <= 0.006) {
            break;
        }
        candidateDistanceMeters += clamp(finalExactDistance * 0.60, -maximumSnapStepMeters, maximumSnapStepMeters);
    }

    const float3 finalProbePoint = rayOrigin + rayDirectionUnit * candidateDistanceMeters;
    finalExactDistance = evaluateCatalogLandformSignedDistanceMeters(
        frameUniforms, geologicalUniforms, stratigraphyRecords,
        evaluateCatalogLandformMacroHeight(specimenKind, finalProbePoint.xz), finalProbePoint,
        effectiveFilterWidthMeters);

    bool snapConverged = abs(finalExactDistance) <= convergenceToleranceMeters &&
                         abs(candidateDistanceMeters - coarseDistanceMeters) <= maximumSnapDriftMeters;

    // When grazing past a thin trilinear lip halo into air, do a short bounded forward trace to catch the recess wall.
    if (!snapConverged && finalExactDistance > 0.0) {
        const float maximumRecoveryDistance = coarseDistanceMeters + max(volumeFilterWidthMeters * 10.0, 1.4);
        float recoveryDistance = max(candidateDistanceMeters, coarseDistanceMeters);
        float recoverySignedDistance = finalExactDistance;
        [loop]
        for (uint stepIndex = 0u; stepIndex < 4u; ++stepIndex) {
            recoveryDistance += clamp(recoverySignedDistance * 0.60, 0.025, maximumSnapStepMeters);
            if (recoveryDistance > maximumRecoveryDistance) {
                break;
            }
            const float3 recoveryPoint = rayOrigin + rayDirectionUnit * recoveryDistance;
            recoverySignedDistance = evaluateCatalogLandformSignedDistanceMeters(
                frameUniforms, geologicalUniforms, stratigraphyRecords,
                evaluateCatalogLandformMacroHeight(specimenKind, recoveryPoint.xz), recoveryPoint,
                effectiveFilterWidthMeters);
            if (abs(recoverySignedDistance) <= convergenceToleranceMeters) {
                candidateDistanceMeters = recoveryDistance + clamp(recoverySignedDistance * 0.5, -0.06, 0.06);
                snapConverged = true;
                break;
            }
        }
    }

    const float resolvedDistanceMeters = snapConverged ? candidateDistanceMeters : coarseDistanceMeters;
    const float3 hitPointMeters = rayOrigin + rayDirectionUnit * resolvedDistanceMeters;
    const CatalogLandformMacroSample centerMacro = evaluateCatalogLandformMacroHeight(specimenKind, hitPointMeters.xz);
    const GpuColumnContextCell centerContext =
        buildLocalLandformColumnContext(geologicalUniforms.columnContext, centerMacro);

    StratigraphicHorizonSample centerHorizonSample;
    const VolumeStackTetrahedronCache centerCache = prepareVolumeStackTetrahedronCache(
        geologicalUniforms.grid, hitPointMeters, centerContext, geologicalUniforms.recipe, stratigraphyRecords, 0u,
        effectiveFilterWidthMeters, 1.0, centerHorizonSample);

    float3 normalUnit = coarseNormalUnit;
    if (snapConverged) {
        const float epsilonMeters =
            clamp(max(resolvedDistanceMeters * 0.0014, effectiveFilterWidthMeters * 0.28), 0.004, 0.048);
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
                stratigraphyRecords, 0u, effectiveFilterWidthMeters, 1.0, tapMacro.terrainGradientHorizontal);
            if (specimenKind == catalogSpecimenRockyRidgeArch) {
                tapVolumeDistance =
                    polynomialSmoothMax(tapVolumeDistance, -evaluateCatalogNaturalArchApertureMeters(tapPoint), 0.48);
            }
            const float tapCutout = evaluateRoundedBoxSignedDistanceMeters(tapPoint - boxCenter, boxHalfExtents, 0.05);
            rawGradient += tetrahedronDirections[tapIndex] * polynomialSmoothMax(tapVolumeDistance, tapCutout, 0.035);
        }

        const float gradientLength = length(rawGradient);
        if (gradientLength > 1.0e-5) {
            const float3 analyticalNormalUnit = rawGradient / gradientLength;
            const float analyticalDotView = dot(analyticalNormalUnit, -rayDirectionUnit);
            const float coarseAgreement = dot(analyticalNormalUnit, coarseNormalUnit);
            // A true front-facing entry hit has dot(grad, -ray) >= 0; reject or blend backward ledge-lip gradients.
            if (analyticalDotView > 0.05 && coarseAgreement > 0.05) {
                const float confidenceWeight =
                    smoothstep(0.05, 0.24, analyticalDotView) * smoothstep(0.05, 0.35, coarseAgreement);
                normalUnit = normalize(lerp(coarseNormalUnit, analyticalNormalUnit, confidenceWeight));
            }
        }
    }

    const float normalDotView = dot(normalUnit, -rayDirectionUnit);
    if (normalDotView < 0.05) {
        normalUnit = normalize(normalUnit - rayDirectionUnit * (0.05 - normalDotView));
    }

    const float3 boxCenter = frameUniforms.specimenCenterOffsetAndBaseElevation.xyz;
    const float3 boxHalfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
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
    sample.hitPointAndEyeDistanceMeters = float4(hitPointMeters, resolvedDistanceMeters);
    sample.geometricNormalAndLightingFactors.xyz = normalUnit;
    geometrySamples[pixelLinearIndex] = sample;
}
