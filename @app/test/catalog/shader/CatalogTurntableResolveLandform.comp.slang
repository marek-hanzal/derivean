// Pass 3a (General Landform Analytical Surface Resolve): runs strictly on VolumeStack landform hit pixels, snapping
// cleanly onto the analytical zero-isosurface (2 bounded Newton steps + short grazing recovery) and computing
// camera-facing 3-tap forward-difference normals reusing the center evaluation (-25% ALU vs 4-tap tetrahedron).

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
    const float maximumSnapStepMeters = max(volumeFilterWidthMeters * 2.5, 0.22);
    const float convergenceToleranceMeters = max(volumeFilterWidthMeters * 0.60, 0.04);
    const float maximumSnapDriftMeters = max(volumeFilterWidthMeters * 5.0, 0.60);

    // 2 guarded analytical Newton steps (no redundant post-loop re-evaluation).
    float candidateDistanceMeters = coarseDistanceMeters;
    float finalExactDistance = 0.0;
    [loop]
    for (uint refineIndex = 0u; refineIndex < 2u; ++refineIndex) {
        const float3 probePoint = rayOrigin + rayDirectionUnit * candidateDistanceMeters;
        const CatalogLandformMacroSample probeMacro = evaluateCatalogLandformMacroHeight(specimenKind, probePoint.xz);
        finalExactDistance = evaluateCatalogLandformSignedDistanceMeters(
            frameUniforms, geologicalUniforms, stratigraphyRecords, probeMacro, probePoint, effectiveFilterWidthMeters);
        if (abs(finalExactDistance) <= 0.008) {
            break;
        }
        candidateDistanceMeters += clamp(finalExactDistance * 0.68, -maximumSnapStepMeters, maximumSnapStepMeters);
    }

    bool snapConverged = abs(finalExactDistance) <= convergenceToleranceMeters &&
                         abs(candidateDistanceMeters - coarseDistanceMeters) <= maximumSnapDriftMeters;

    if (!snapConverged && finalExactDistance > 0.025) {
        const float maximumRecoveryDistance = coarseDistanceMeters + max(volumeFilterWidthMeters * 8.0, 1.1);
        float recoveryDistance = max(candidateDistanceMeters, coarseDistanceMeters);
        float recoverySignedDistance = finalExactDistance;
        [loop]
        for (uint stepIndex = 0u; stepIndex < 2u; ++stepIndex) {
            recoveryDistance += clamp(recoverySignedDistance * 0.65, 0.025, maximumSnapStepMeters);
            if (recoveryDistance > maximumRecoveryDistance) {
                break;
            }
            const float3 recoveryPoint = rayOrigin + rayDirectionUnit * recoveryDistance;
            recoverySignedDistance = evaluateCatalogLandformSignedDistanceMeters(
                frameUniforms, geologicalUniforms, stratigraphyRecords,
                evaluateCatalogLandformMacroHeight(specimenKind, recoveryPoint.xz), recoveryPoint,
                effectiveFilterWidthMeters);
            if (abs(recoverySignedDistance) <= convergenceToleranceMeters) {
                candidateDistanceMeters = recoveryDistance + clamp(recoverySignedDistance * 0.5, -0.05, 0.05);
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

    const float3 boxCenter = frameUniforms.specimenCenterOffsetAndBaseElevation.xyz;
    const float3 boxHalfExtents = frameUniforms.specimenHalfExtentsAndDetailScale.xyz;
    const float centerCutout = evaluateRoundedBoxSignedDistanceMeters(hitPointMeters - boxCenter, boxHalfExtents, 0.05);
    GpuColumnContextCell opticalContext = centerContext;
    if (abs(centerCutout) < 0.10) {
        opticalContext.elevationAndWater.w = max(opticalContext.elevationAndWater.w, 1.6);
    }

    float centerVolumeDistanceMeters = 0.0;
    ResolvedSurfaceSample resolvedSurfaceSample = evaluateVolumeStackSurfaceSampleFromCenterCache(
        geologicalUniforms.grid, hitPointMeters, coarseNormalUnit, float3(0.0, 1.0, 0.0), pixelConeRadiusMeters, 0.0,
        opticalContext, geologicalUniforms.recipe, centerCache, centerHorizonSample, 1.0, centerVolumeDistanceMeters,
        visibilityChannelSparseSignedDistanceField, centerMacro.terrainGradientHorizontal);

    float3 normalUnit = coarseNormalUnit;
    if (snapConverged) {
        float centerCombinedDistance = centerVolumeDistanceMeters;
        if (specimenKind == catalogSpecimenRockyRidgeArch) {
            centerCombinedDistance = polynomialSmoothMax(
                centerCombinedDistance, -evaluateCatalogNaturalArchApertureMeters(hitPointMeters), 0.48);
        }
        centerCombinedDistance = polynomialSmoothMax(centerCombinedDistance, centerCutout, 0.035);

        const float epsilonMeters =
            clamp(max(resolvedDistanceMeters * 0.0014, effectiveFilterWidthMeters * 0.28), 0.004, 0.042);
        const float3 axisSign = float3(rayDirectionUnit.x <= 0.0 ? 1.0 : -1.0, rayDirectionUnit.y <= 0.0 ? 1.0 : -1.0,
                                       rayDirectionUnit.z <= 0.0 ? 1.0 : -1.0);
        static const float3 unitAxes[3] = {
            float3(1.0, 0.0, 0.0),
            float3(0.0, 1.0, 0.0),
            float3(0.0, 0.0, 1.0),
        };
        const float signArray[3] = {axisSign.x, axisSign.y, axisSign.z};

        float3 forwardDeltas = float3(0.0, 0.0, 0.0);
        [loop]
        for (uint axisIndex = 0u; axisIndex < 3u; ++axisIndex) {
            const float3 offsetMeters = unitAxes[axisIndex] * (signArray[axisIndex] * epsilonMeters);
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
            const float tapCombinedDistance = polynomialSmoothMax(tapVolumeDistance, tapCutout, 0.035);
            forwardDeltas[axisIndex] = (tapCombinedDistance - centerCombinedDistance) * signArray[axisIndex];
        }

        const float gradientLength = length(forwardDeltas);
        if (gradientLength > 1.0e-5) {
            const float3 analyticalNormalUnit = forwardDeltas / gradientLength;
            const float analyticalDotView = dot(analyticalNormalUnit, -rayDirectionUnit);
            const float coarseAgreement = dot(analyticalNormalUnit, coarseNormalUnit);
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
    resolvedSurfaceSample.word0.x = packOctahedralUnitNormalSnorm16(normalUnit);
    sample.surfaceSample = resolvedSurfaceSample;
    sample.hitPointAndEyeDistanceMeters = float4(hitPointMeters, resolvedDistanceMeters);
    sample.geometricNormalAndLightingFactors.xyz = normalUnit;
    geometrySamples[pixelLinearIndex] = sample;
}
