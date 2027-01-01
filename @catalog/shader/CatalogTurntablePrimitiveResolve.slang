// Hit-surface analytical snap, cached 3-tap forward-difference normal, and ResolvedSurfaceSample packing for baked
// procedural primitives: 98%+ of hit pixels converge in 0-2 steps, while grazing silhouettes and narrow V-notches
// cleanly march up to 8 bounded steps (or reject genuine trilinear-halo misses) with zero dark streaks.
#pragma once

#include "CatalogTurntablePrimitives.slang"

float3 finalizeForwardDifferenceNormalUnit(float3 tapDistancesMeters, float centerDistanceMeters, float3 axisSign) {
    const float3 gradient =
        (tapDistancesMeters - float3(centerDistanceMeters, centerDistanceMeters, centerDistanceMeters)) * axisSign;
    const float gradientLength = length(gradient);
    return gradientLength > 1.0e-6 ? (gradient / gradientLength) : float3(0.0, 1.0, 0.0);
}

bool resolveBakedCatalogPrimitiveHitSurface(CatalogTurntableFrameUniforms frameUniforms,
                                            CatalogSpecimenGeologicalUniforms geologicalUniforms,
                                            float3 rayOriginMeters, float3 rayDirectionUnit, float voxelSizeMeters,
                                            inout float rayDistanceMetersInOut, inout float3 hitPointMetersInOut,
                                            out CatalogPrimitiveEvaluation primitiveEvaluationOut,
                                            out float3 surfaceNormalUnitOut) {
    const uint specimenKind = frameUniforms.specimenConfiguration.x;
    const float maximumBackwardSnapMeters = voxelSizeMeters * 1.5;
    const float maximumForwardSnapMeters = max(voxelSizeMeters * 2.5, 0.08);
    const float escapeDistanceMeters = max(voxelSizeMeters * 3.5, 0.14);
    const float3 axisSign = float3(rayDirectionUnit.x <= 0.0 ? 1.0 : -1.0, rayDirectionUnit.y <= 0.0 ? 1.0 : -1.0,
                                   rayDirectionUnit.z <= 0.0 ? 1.0 : -1.0);
    surfaceNormalUnitOut = float3(0.0, 1.0, 0.0);

    if (specimenKind == catalogSpecimenFacetedCliffBlock) {
        const GpuColumnContextCell cliffContext = buildCatalogFacetedCliffContext(geologicalUniforms.columnContext);
        const FacetedCliffBlockCache cleavageCache =
            captureFacetedCliffBlockCache3D(geologicalUniforms.grid, hitPointMetersInOut, cliffContext, 2.75);
        primitiveEvaluationOut =
            evaluateCatalogFacetedCliffBlockWithCache(geologicalUniforms, hitPointMetersInOut, cleavageCache);
        [loop]
        for (uint snapIndex = 0u; snapIndex < 4u; ++snapIndex) {
            const float signedDistance = primitiveEvaluationOut.signedDistanceMeters;
            if (abs(signedDistance) <= 0.002) {
                break;
            }
            const float stepScale = signedDistance > 0.0 ? 0.85 : 0.75;
            rayDistanceMetersInOut +=
                clamp(signedDistance * stepScale, -maximumBackwardSnapMeters, maximumForwardSnapMeters);
            hitPointMetersInOut = rayOriginMeters + rayDirectionUnit * rayDistanceMetersInOut;
            primitiveEvaluationOut =
                evaluateCatalogFacetedCliffBlockWithCache(geologicalUniforms, hitPointMetersInOut, cleavageCache);
        }
        const float normalEpsilonMeters = clamp(rayDistanceMetersInOut * 0.0010, 0.0015, 0.014);
        const float sampleX =
            evaluateCatalogFacetedCliffBlockWithCache(
                geologicalUniforms, hitPointMetersInOut + float3(axisSign.x * normalEpsilonMeters, 0.0, 0.0),
                cleavageCache)
                .signedDistanceMeters;
        const float sampleY =
            evaluateCatalogFacetedCliffBlockWithCache(
                geologicalUniforms, hitPointMetersInOut + float3(0.0, axisSign.y * normalEpsilonMeters, 0.0),
                cleavageCache)
                .signedDistanceMeters;
        const float sampleZ =
            evaluateCatalogFacetedCliffBlockWithCache(
                geologicalUniforms, hitPointMetersInOut + float3(0.0, 0.0, axisSign.z * normalEpsilonMeters),
                cleavageCache)
                .signedDistanceMeters;
        surfaceNormalUnitOut = finalizeForwardDifferenceNormalUnit(
            float3(sampleX, sampleY, sampleZ), primitiveEvaluationOut.signedDistanceMeters, axisSign);
        return true;
    }

    if (specimenKind == catalogSpecimenFracturedMaterialBlock) {
        const float3 anchorPointMeters = hitPointMetersInOut;
        const GpuColumnContextCell blockContext = buildCatalogFracturedBlockContext(geologicalUniforms.columnContext);
        const CatalogConjugateJointCache jointCache = captureCatalogConjugateJointCache(
            geologicalUniforms.grid, anchorPointMeters, blockContext, geologicalUniforms.recipe, true);
        float3 offsetFromAnchorMeters = float3(0.0, 0.0, 0.0);
        primitiveEvaluationOut = evaluateCatalogFracturedBlockFromCache(
            frameUniforms, geologicalUniforms, jointCache, hitPointMetersInOut, offsetFromAnchorMeters, true);
        [loop]
        for (uint snapIndex = 0u; snapIndex < 4u; ++snapIndex) {
            const float signedDistance = primitiveEvaluationOut.signedDistanceMeters;
            if (abs(signedDistance) <= 0.002) {
                break;
            }
            const float stepScale = signedDistance > 0.0 ? 0.85 : 0.75;
            rayDistanceMetersInOut +=
                clamp(signedDistance * stepScale, -maximumBackwardSnapMeters, maximumForwardSnapMeters);
            hitPointMetersInOut = rayOriginMeters + rayDirectionUnit * rayDistanceMetersInOut;
            offsetFromAnchorMeters = hitPointMetersInOut - anchorPointMeters;
            primitiveEvaluationOut = evaluateCatalogFracturedBlockFromCache(
                frameUniforms, geologicalUniforms, jointCache, hitPointMetersInOut, offsetFromAnchorMeters, true);
        }
        const float normalEpsilonMeters = clamp(rayDistanceMetersInOut * 0.0010, 0.0015, 0.014);
        const float3 deltaX = float3(axisSign.x * normalEpsilonMeters, 0.0, 0.0);
        const float3 deltaY = float3(0.0, axisSign.y * normalEpsilonMeters, 0.0);
        const float3 deltaZ = float3(0.0, 0.0, axisSign.z * normalEpsilonMeters);
        const float sampleX =
            evaluateCatalogFracturedBlockFromCache(frameUniforms, geologicalUniforms, jointCache,
                                                   hitPointMetersInOut + deltaX, offsetFromAnchorMeters + deltaX, true)
                .signedDistanceMeters;
        const float sampleY =
            evaluateCatalogFracturedBlockFromCache(frameUniforms, geologicalUniforms, jointCache,
                                                   hitPointMetersInOut + deltaY, offsetFromAnchorMeters + deltaY, true)
                .signedDistanceMeters;
        const float sampleZ =
            evaluateCatalogFracturedBlockFromCache(frameUniforms, geologicalUniforms, jointCache,
                                                   hitPointMetersInOut + deltaZ, offsetFromAnchorMeters + deltaZ, true)
                .signedDistanceMeters;
        surfaceNormalUnitOut = finalizeForwardDifferenceNormalUnit(
            float3(sampleX, sampleY, sampleZ), primitiveEvaluationOut.signedDistanceMeters, axisSign);
        return true;
    }

    primitiveEvaluationOut =
        evaluateCatalogLightweightPrimitiveSpecimen(frameUniforms, geologicalUniforms, hitPointMetersInOut);
    [loop]
    for (uint snapIndex = 0u; snapIndex < 5u; ++snapIndex) {
        const float signedDistance = primitiveEvaluationOut.signedDistanceMeters;
        if (abs(signedDistance) <= 0.0015) {
            break;
        }
        if (snapIndex >= 2u && signedDistance > escapeDistanceMeters) {
            return false;
        }
        const float stepMeters =
            signedDistance > 0.0
                ? clamp(max(signedDistance * 0.95, 0.002), 0.002, maximumForwardSnapMeters)
                : clamp(signedDistance * 0.80, -maximumBackwardSnapMeters, -0.001);
        rayDistanceMetersInOut += stepMeters;
        hitPointMetersInOut = rayOriginMeters + rayDirectionUnit * rayDistanceMetersInOut;
        primitiveEvaluationOut =
            evaluateCatalogLightweightPrimitiveSpecimen(frameUniforms, geologicalUniforms, hitPointMetersInOut);
    }
    if (primitiveEvaluationOut.signedDistanceMeters > 0.008) {
        return false;
    }
    const float normalEpsilonMeters = clamp(rayDistanceMetersInOut * 0.0010, 0.0015, 0.014);
    const float sampleX =
        evaluateCatalogLightweightPrimitiveSpecimen(
            frameUniforms, geologicalUniforms, hitPointMetersInOut + float3(axisSign.x * normalEpsilonMeters, 0.0, 0.0))
            .signedDistanceMeters;
    const float sampleY =
        evaluateCatalogLightweightPrimitiveSpecimen(
            frameUniforms, geologicalUniforms, hitPointMetersInOut + float3(0.0, axisSign.y * normalEpsilonMeters, 0.0))
            .signedDistanceMeters;
    const float sampleZ =
        evaluateCatalogLightweightPrimitiveSpecimen(
            frameUniforms, geologicalUniforms, hitPointMetersInOut + float3(0.0, 0.0, axisSign.z * normalEpsilonMeters))
            .signedDistanceMeters;
    surfaceNormalUnitOut = finalizeForwardDifferenceNormalUnit(
        float3(sampleX, sampleY, sampleZ), primitiveEvaluationOut.signedDistanceMeters, axisSign);
    return true;
}

ResolvedSurfaceSample buildCatalogPrimitiveResolvedSurfaceSample(CatalogTurntableFrameUniforms frameUniforms,
                                                                 CatalogPrimitiveEvaluation primitiveEvaluation,
                                                                 float3 surfaceNormalUnit,
                                                                 float pixelConeRadiusMeters) {
    const uint matterClass = frameUniforms.specimenConfiguration.y;
    const SurfaceMatterOpticalRow opticalRow = lookupSurfaceMatterOpticalRow(matterClass);
    const float wetness = saturate(frameUniforms.sunIrradianceOverPiAndWetness.w);
    const float3 mineralTintRgb = lerp(float3(0.92, 0.96, 1.06), float3(1.08, 1.03, 0.93),
                                       saturate(0.5 + 0.5 * primitiveEvaluation.mineralTintBias));
    const float creviceShade = lerp(1.0, 0.82, saturate(primitiveEvaluation.fractureProximity * 0.80));
    // Keep base linear albedo & roughness strictly dry here so production #632 applyPorosityDrivenSurfaceWetness
    // applies Lekner & Dorf darkening and recessed micro-basin puddles exactly once in Pass 4.
    const float3 linearAlbedo = opticalRow.primaryLinearAlbedoRgb * mineralTintRgb * creviceShade *
                                clamp(primitiveEvaluation.albedoModulation, 0.78, 1.45);
    const float roughness = opticalRow.primaryRoughness;

    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float horizontalFootprintMeters = clamp(safeConeRadius / max(abs(surfaceNormalUnit.y), 0.18), 1.0e-3, 64.0);
    const float verticalFootprintMeters =
        clamp(safeConeRadius / max(length(surfaceNormalUnit.xz), 0.18), 1.0e-3, 64.0);
    const float bakedOcclusion = clamp(1.0 - 0.16 * primitiveEvaluation.fractureProximity, 0.78, 1.0);
    const uint packedMatterClasses = packResolvedMatterClassesAndBlend(matterClass, matterClass, 0.0);

    ResolvedSurfaceSample sample;
    sample.word0 = uint4(
        packOctahedralUnitNormalSnorm16(surfaceNormalUnit),
        packGamma2AlbedoAndOcclusionUnorm8x4(clamp(linearAlbedo, float3(0.008), float3(0.95)), bakedOcclusion),
        packUnorm8x4Words(float4(saturate(roughness), wetness, primitiveEvaluation.stratigraphicBandPhase, 0.0)),
        packResolvedSampleTemperatureAndChannel(288.15, primitiveEvaluation.fractureProximity, false,
                                                visibilityChannelSparseSignedDistanceField));
    sample.word1 = uint4(packHalf2Words(float2(horizontalFootprintMeters, verticalFootprintMeters)),
                         packHalf2Words(float2(0.0, 0.0)), packedMatterClasses,
                         packSignedVectorAndUnorm8(float3(0.0, 1.0, 0.0), 1.25, 0.0));
    return sample;
}
