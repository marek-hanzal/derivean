// Lightweight primitive rock pieces & #632 material specimens reusing production @render/shader/ primitives
// (strictly omits 5-pass VolumeStack so CatalogTurntableRaymarch stays tiny, fast-compiling, and 200+ FPS).
#pragma once

#include "planet-surface/SurfaceMatterClassTable.slang"
#include "sparse-sdf/VolumeStackFacetedCliffBlocks.slang"
#include "sparse-sdf/VolumeStackFracture.slang"
#include "CatalogTurntableFrameTypes.slang"

// Matches C++ CatalogSpecimenGeologicalUniforms (768 bytes, 48 x 16B std140).
struct CatalogSpecimenGeologicalUniforms {
    SparseSdfGridUniforms grid;
    GpuColumnContextCell columnContext;
    GpuGeologicalStackRecipe recipe;
};

struct CatalogPrimitiveEvaluation {
    float signedDistanceMeters;
    float fractureProximity;
    float albedoModulation;
    float mineralTintBias;
    float stratigraphicBandPhase;
};

float3 evaluateCatalogWetSurfaceAlbedoRgb(float3 dryAlbedoRgb, float wetnessFraction) {
    const float clampedWetness = saturate(wetnessFraction);
    if (clampedWetness <= 1.0e-4) {
        return dryAlbedoRgb;
    }
    const float3 darkened = dryAlbedoRgb * lerp(float3(0.42, 0.40, 0.38), float3(0.72, 0.70, 0.68), dryAlbedoRgb);
    return lerp(dryAlbedoRgb, darkened, clampedWetness);
}

CatalogPrimitiveEvaluation evaluateCatalogPrimitiveSpecimen(CatalogTurntableFrameUniforms frameUniforms,
                                                            CatalogSpecimenGeologicalUniforms geologicalUniforms,
                                                            float3 chartPointMeters) {
    CatalogPrimitiveEvaluation evaluation;
    evaluation.signedDistanceMeters = 1.0e5;
    evaluation.fractureProximity = 0.0;
    evaluation.albedoModulation = 1.0;
    evaluation.mineralTintBias = 0.0;
    evaluation.stratigraphicBandPhase = 0.5;

    const uint specimenKind = frameUniforms.specimenConfiguration.x;
    if (specimenKind == catalogSpecimenRockBoulder) {
        const float3 primaryAxisUnit = normalize(float3(0.24, 1.0, -0.16));
        const float3 secondaryAxisUnit = buildSafeOrthonormalTangent(primaryAxisUnit, float3(0.92, 0.14, 0.36));
        const float3 tertiaryAxisUnit = normalize(cross(primaryAxisUnit, secondaryAxisUnit));
        const float polyhedronDistance = evaluateConvexPolyhedronRockBlockMeters(
            chartPointMeters - float3(0.0, 1.48, 0.0), primaryAxisUnit, secondaryAxisUnit, tertiaryAxisUnit,
            float3(1.92, 2.38, 1.84), 0.045, 1.04);
        const float chipRelief =
            evaluateWorldLockedNoiseSigned(geologicalUniforms.grid, chartPointMeters, 1.65, 0x424F5531u) * 0.09 +
            evaluateWorldLockedNoiseSigned(geologicalUniforms.grid, chartPointMeters, 0.62, 0x424F5532u) * 0.025;
        evaluation.signedDistanceMeters = polynomialSmoothMax(polyhedronDistance + chipRelief, -chartPointMeters.y, 0.04);
        evaluation.fractureProximity = saturate(-chipRelief * 4.5);
        evaluation.stratigraphicBandPhase = saturate(0.5 + 0.4 * sin(chartPointMeters.y * 1.4));
    } else if (specimenKind == catalogSpecimenFacetedCliffBlock) {
        const float baseBlock = evaluateRoundedBoxSignedDistanceMeters(
            chartPointMeters - float3(0.0, 2.75, 0.0), float3(2.95, 2.75, 2.75), 0.06);
        GpuColumnContextCell cliffContext = geologicalUniforms.columnContext;
        cliffContext.elevationAndWater.w = 1.6;
        float creviceProximity = 0.0;
        float exposedMask = 0.0;
        float blockAlbedo = 1.0;
        float blockTint = 0.0;
        const float facetedDistance = evaluateFacetedCliffBlocks3D(
            geologicalUniforms.grid, chartPointMeters, baseBlock, cliffContext, 2.75, 0.035, 1.0, 104729u,
            makeEmptyFacetedCliffBlockCache(), creviceProximity, exposedMask, blockAlbedo, blockTint);
        const float specimenCutout = evaluateRoundedBoxSignedDistanceMeters(
            chartPointMeters - float3(0.0, 3.2, 0.0), float3(3.45, 3.2, 3.45), 0.04);
        evaluation.signedDistanceMeters = polynomialSmoothMax(facetedDistance, specimenCutout, 0.03);
        evaluation.fractureProximity = creviceProximity;
        evaluation.albedoModulation = blockAlbedo;
        evaluation.mineralTintBias = blockTint;
    } else if (specimenKind == catalogSpecimenPebbleCobble) {
        const float3 axisPrimaryHero = normalize(float3(-0.18, 1.0, 0.22));
        const float3 axisSecondaryHero = buildSafeOrthonormalTangent(axisPrimaryHero, float3(0.88, 0.12, 0.45));
        const float3 axisTertiaryHero = normalize(cross(axisPrimaryHero, axisSecondaryHero));
        const float heroCobble = evaluateConvexPolyhedronRockBlockMeters(
            chartPointMeters - float3(-0.14, 0.29, -0.04), axisPrimaryHero, axisSecondaryHero, axisTertiaryHero,
            float3(0.30, 0.42, 0.34), 0.075, 0.98);
        const float secondaryCobble = evaluateConvexPolyhedronRockBlockMeters(
            chartPointMeters - float3(0.42, 0.16, 0.14), normalize(float3(0.35, 0.92, -0.18)),
            normalize(float3(0.90, -0.30, 0.31)), normalize(float3(0.22, -0.26, -0.94)),
            float3(0.17, 0.23, 0.19), 0.052, 1.02);
        const float smallPebble = evaluateConvexPolyhedronRockBlockMeters(
            chartPointMeters - float3(-0.46, 0.10, 0.30), normalize(float3(-0.28, 0.95, -0.14)),
            normalize(float3(0.94, 0.24, 0.24)), normalize(float3(0.18, -0.20, -0.96)),
            float3(0.11, 0.15, 0.13), 0.038, 1.05);
        const float microGrain =
            evaluateWorldLockedNoiseSigned(geologicalUniforms.grid, chartPointMeters, 0.22, 0x50454231u) * 0.012;
        evaluation.signedDistanceMeters =
            polynomialSmoothMax(min(heroCobble, min(secondaryCobble, smallPebble)) + microGrain, -chartPointMeters.y, 0.015);
        evaluation.fractureProximity = saturate(-microGrain * 18.0);
    } else if (specimenKind == catalogSpecimenFracturedPrismColumn) {
        const float3 standingPoint = chartPointMeters - float3(-0.28, 1.75, -0.12);
        const float3 tiltedStanding = float3(standingPoint.x - 0.10 * standingPoint.y,
                                             standingPoint.z + 0.06 * standingPoint.y, standingPoint.y);
        float standingPrism = evaluateHexagonalPrismSignedDistanceMeters(tiltedStanding, 0.68, 1.95) - 0.016;
        const float obliqueBreakPlane =
            dot(chartPointMeters - float3(-0.28, 3.22, -0.12), normalize(float3(0.32, 1.0, -0.24)));
        standingPrism = polynomialSmoothMax(standingPrism, obliqueBreakPlane, 0.022);
        const float crossJointDistance = abs(chartPointMeters.y - 1.55 + 0.06 * chartPointMeters.x);
        standingPrism += 0.024 * (1.0 - smoothstep(0.0, 0.055, crossJointDistance));

        const float3 fallenOffset = chartPointMeters - float3(0.88, 0.56, 0.48);
        const float3 axisZ = normalize(float3(0.76, 0.14, 0.63));
        const float3 axisX = buildSafeOrthonormalTangent(axisZ, float3(0.0, 1.0, 0.0));
        const float3 axisY = cross(axisZ, axisX);
        const float3 fallenLocal = float3(dot(fallenOffset, axisX), dot(fallenOffset, axisY), dot(fallenOffset, axisZ));
        const float fallenSegment = evaluateHexagonalPrismSignedDistanceMeters(fallenLocal, 0.58, 0.88) - 0.015;
        evaluation.signedDistanceMeters =
            polynomialSmoothMax(min(standingPrism, fallenSegment), -chartPointMeters.y, 0.018);
        evaluation.fractureProximity = saturate((1.0 - smoothstep(0.0, 0.09, crossJointDistance)) * 0.72);
    } else if (specimenKind == catalogSpecimenMaterialSphere) {
        const float sphereDistance = length(chartPointMeters - float3(0.0, 1.48, 0.0)) - 1.35;
        const float collarDistance = evaluateCylinderSignedDistanceMeters(
            chartPointMeters - float3(0.0, 0.14, 0.0), 0.78, 0.14, 0.04);
        evaluation.signedDistanceMeters = min(sphereDistance, collarDistance);
        evaluation.stratigraphicBandPhase = saturate(0.5 + 0.45 * sin(chartPointMeters.y * 2.8));
    } else if (specimenKind == catalogSpecimenMaterialSlab) {
        const float microBasinWave =
            0.022 * sin(chartPointMeters.x * 1.45) * cos(chartPointMeters.z * 1.35) +
            0.012 * evaluateWorldLockedNoiseSigned(geologicalUniforms.grid, chartPointMeters, 0.95, 0x534C4142u);
        const float baseSlab = evaluateRoundedBoxSignedDistanceMeters(
            chartPointMeters - float3(0.0, 0.36, 0.0), float3(2.35, 0.36, 2.35), 0.055);
        evaluation.signedDistanceMeters = baseSlab + microBasinWave * smoothstep(0.20, 0.65, chartPointMeters.y);
        evaluation.stratigraphicBandPhase = saturate(0.5 + 0.45 * sin(chartPointMeters.y * 5.0));
    } else if (specimenKind == catalogSpecimenFracturedMaterialBlock) {
        const float baseCube = evaluateRoundedBoxSignedDistanceMeters(
            chartPointMeters - float3(0.0, 1.65, 0.0), float3(1.65, 1.65, 1.65), 0.045);
        GpuColumnContextCell blockContext = geologicalUniforms.columnContext;
        blockContext.elevationAndWater.x = 3.30;
        blockContext.elevationAndWater.w = 1.4;
        const StratigraphicWarpSample warpSample = evaluateStratigraphicWarp3D(
            geologicalUniforms.grid, chartPointMeters, blockContext, geologicalUniforms.recipe, 0.01);
        StratigraphicHorizonSample syntheticHorizon;
        syntheticHorizon.hardness = 0.78;
        syntheticHorizon.brittleness = 0.85;
        syntheticHorizon.linearAlbedoRgb = frameUniforms.overrideLinearAlbedoAndRoughness.xyz;
        syntheticHorizon.roughness = frameUniforms.overrideLinearAlbedoAndRoughness.w;
        syntheticHorizon.primaryMatterClass = frameUniforms.specimenConfiguration.y;
        syntheticHorizon.secondaryMatterClass = frameUniforms.specimenConfiguration.y;
        syntheticHorizon.secondaryMatterBlend = 0.0;
        syntheticHorizon.stratigraphicBandPhase = saturate(0.5 + 0.45 * sin(chartPointMeters.y * 3.8));
        syntheticHorizon.partingSeamIntensity = 0.0;
        const FractureBreakupResult fractureResult = evaluateFractureBreakup3D(
            geologicalUniforms.grid, chartPointMeters, baseCube, blockContext, geologicalUniforms.recipe, warpSample,
            syntheticHorizon, 1.0, float2(0.0, 0.0));
        evaluation.signedDistanceMeters =
            polynomialSmoothMax(fractureResult.signedDistanceMeters, -chartPointMeters.y, 0.02);
        evaluation.fractureProximity = fractureResult.fractureProximity;
        evaluation.stratigraphicBandPhase = syntheticHorizon.stratigraphicBandPhase;
    }
    return evaluation;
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
    const float creviceShade = lerp(1.0, 0.86, saturate(primitiveEvaluation.fractureProximity * 0.72));
    float3 linearAlbedo = opticalRow.primaryLinearAlbedoRgb * mineralTintRgb * creviceShade *
                          clamp(primitiveEvaluation.albedoModulation, 0.80, 1.45);
    linearAlbedo =
        evaluateCatalogWetSurfaceAlbedoRgb(linearAlbedo, wetness * (1.0 - opticalRow.cryosphereCoverFlag * 0.85));
    const float roughness =
        lerp(opticalRow.primaryRoughness, 0.22, wetness * 0.65 * (1.0 - opticalRow.cryosphereCoverFlag));

    const float safeConeRadius = max(pixelConeRadiusMeters, 1.0e-3);
    const float horizontalFootprintMeters = clamp(safeConeRadius / max(abs(surfaceNormalUnit.y), 0.18), 1.0e-3, 64.0);
    const float verticalFootprintMeters =
        clamp(safeConeRadius / max(length(surfaceNormalUnit.xz), 0.18), 1.0e-3, 64.0);
    const float bakedOcclusion = clamp(1.0 - 0.10 * primitiveEvaluation.fractureProximity, 0.84, 1.0);
    const uint packedMatterClasses = (matterClass & 0xFu) | ((matterClass & 0xFu) << 4u);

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
