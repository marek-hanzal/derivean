// Cohesive procedural primitive SDF library (306 lines): owns all 7 catalog primitive specimen distance evaluators
// plus the lightweight conjugate-joint cache shared by Pass 1 192^3 volume baking and Pass 2 hit-pixel refinement.
#pragma once

#include "planet-surface/SurfaceMatterClassTable.slang"
#include "sparse-sdf/VolumeStackFacetedCliffBlocks.slang"
#include "sparse-sdf/VolumeStackFracture.slang"
#include "CatalogTurntableGeologicalSchema.slang"

struct CatalogPrimitiveEvaluation {
    float signedDistanceMeters;
    float fractureProximity;
    float albedoModulation;
    float mineralTintBias;
    float stratigraphicBandPhase;
};

struct CatalogConjugateJointCache {
    StratigraphicWarpSample centerWarpSample;
    uint jointSetCount;
    float fractureApertureMeters;
    float4 segmentBreakValueAndGradient;
    PrecomputedJointPlaneAxis planeZero;
    PrecomputedJointPlaneAxis planeOne;
    PrecomputedJointPlaneAxis planeTwo;
};

GpuColumnContextCell buildCatalogFacetedCliffContext(GpuColumnContextCell baseContext) {
    GpuColumnContextCell cliffContext = baseContext;
    cliffContext.elevationAndWater.w = 1.6;
    return cliffContext;
}

GpuColumnContextCell buildCatalogFracturedBlockContext(GpuColumnContextCell baseContext) {
    GpuColumnContextCell blockContext = baseContext;
    blockContext.elevationAndWater.x = 3.30;
    blockContext.elevationAndWater.w = 1.4;
    return blockContext;
}

CatalogConjugateJointCache captureCatalogConjugateJointCache(SparseSdfGridUniforms grid, float3 anchorPointMeters,
                                                             GpuColumnContextCell blockContext,
                                                             GpuGeologicalStackRecipe recipe, bool computeGradient) {
    CatalogConjugateJointCache cache;
    cache.centerWarpSample =
        computeGradient
            ? evaluateStratigraphicWarpWithJacobian3D(grid, anchorPointMeters, blockContext, recipe, 0.01)
            : evaluateStratigraphicWarp3D(grid, anchorPointMeters, blockContext, recipe, 0.01);
    cache.jointSetCount = uint(round(max(recipe.pass3ArchAndPrecipitate.w, 0.0)));
    cache.fractureApertureMeters = max(recipe.pass4FracturePrimary.w, 0.0);
    cache.segmentBreakValueAndGradient = float4(1.0, 0.0, 0.0, 0.0);
    cache.planeZero = buildPrecomputedJointPlaneAxis(grid, float3(0.0, 1.0, 0.0), 0.0);
    cache.planeOne = cache.planeZero;
    cache.planeTwo = cache.planeZero;

    if (cache.jointSetCount == 0u || cache.fractureApertureMeters <= 1.0e-4) {
        return cache;
    }

    const float jointDipRadians = clamp(recipe.pass4FracturePrimary.z, 0.35, 1.56);
    float sineDip;
    float cosineDip;
    sincos(jointDipRadians, sineDip, cosineDip);

    const float3 normalSetZero = normalize(cache.centerWarpSample.dipChartUnit * sineDip + float3(0.0, cosineDip, 0.0));
    cache.planeZero = buildPrecomputedJointPlaneAxis(grid, normalSetZero, recipe.pass4FracturePrimary.x);
    if (cache.jointSetCount >= 2u) {
        const float3 normalSetOne =
            normalize(cache.centerWarpSample.strikeChartUnit * sineDip - float3(0.0, cosineDip, 0.0));
        cache.planeOne = buildPrecomputedJointPlaneAxis(grid, normalSetOne, recipe.pass4FracturePrimary.y);
    }
    if (cache.jointSetCount >= 3u) {
        const float3 obliqueAxis =
            normalize(cache.centerWarpSample.strikeChartUnit * 0.5 + cache.centerWarpSample.dipChartUnit * 0.8660254);
        const float3 normalSetTwo = normalize(obliqueAxis * sineDip + float3(0.0, cosineDip * 0.5, 0.0));
        cache.planeTwo = buildPrecomputedJointPlaneAxis(
            grid, normalSetTwo, 0.5 * (recipe.pass4FracturePrimary.x + recipe.pass4FracturePrimary.y));
    }

    const float segmentBreakWavelength = max(recipe.pass4FracturePrimary.x * 1.4, 3.0);
    if (computeGradient) {
        const float4 segmentBreakRaw = evaluateExactWorldLockedNoiseValueAndGradientChart(
            grid, anchorPointMeters, segmentBreakWavelength, 0xD4C5A6u);
        cache.segmentBreakValueAndGradient = float4(0.55 + 0.45 * segmentBreakRaw.x, 0.45 * segmentBreakRaw.yzw);
    } else {
        const float segmentBreakSigned =
            evaluateExactWorldLockedNoiseSigned(grid, anchorPointMeters, segmentBreakWavelength, 0xD4C5A6u);
        cache.segmentBreakValueAndGradient = float4(0.55 + 0.45 * segmentBreakSigned, 0.0, 0.0, 0.0);
    }
    return cache;
}

CatalogPrimitiveEvaluation evaluateCatalogFacetedCliffBlockWithCache(
    CatalogSpecimenGeologicalUniforms geologicalUniforms, float3 chartPointMeters,
    FacetedCliffBlockCache cleavageCache) {
    CatalogPrimitiveEvaluation evaluation;
    evaluation.signedDistanceMeters = 1.0e5;
    evaluation.fractureProximity = 0.0;
    evaluation.albedoModulation = 1.0;
    evaluation.mineralTintBias = 0.0;
    evaluation.stratigraphicBandPhase = 0.5;

    const float baseBlock = evaluateRoundedBoxSignedDistanceMeters(
        chartPointMeters - float3(0.0, 2.75, 0.0), float3(2.95, 2.75, 2.75), 0.06);
    const GpuColumnContextCell cliffContext = buildCatalogFacetedCliffContext(geologicalUniforms.columnContext);
    float creviceProximity = 0.0;
    float exposedMask = 0.0;
    float blockAlbedo = 1.0;
    float blockTint = 0.0;
    const float facetedDistance = evaluateFacetedCliffBlocks3D(
        geologicalUniforms.grid, chartPointMeters, baseBlock, cliffContext, 2.75, 0.035, 1.0, 104729u, cleavageCache,
        creviceProximity, exposedMask, blockAlbedo, blockTint);
    const float specimenCutout = evaluateRoundedBoxSignedDistanceMeters(
        chartPointMeters - float3(0.0, 3.2, 0.0), float3(3.45, 3.2, 3.45), 0.04);
    evaluation.signedDistanceMeters = polynomialSmoothMax(facetedDistance, specimenCutout, 0.03);
    evaluation.fractureProximity = creviceProximity;
    evaluation.albedoModulation = blockAlbedo;
    evaluation.mineralTintBias = blockTint;
    return evaluation;
}

CatalogPrimitiveEvaluation evaluateCatalogFracturedBlockFromCache(
    CatalogTurntableFrameUniforms frameUniforms, CatalogSpecimenGeologicalUniforms geologicalUniforms,
    CatalogConjugateJointCache jointCache, float3 chartPointMeters, float3 offsetFromAnchorMeters,
    bool useLinearizedWarp) {
    CatalogPrimitiveEvaluation evaluation;
    evaluation.albedoModulation = 1.0;
    evaluation.mineralTintBias = 0.0;
    evaluation.stratigraphicBandPhase = saturate(0.5 + 0.45 * sin(chartPointMeters.y * 3.8));

    const float baseCube = evaluateRoundedBoxSignedDistanceMeters(
        chartPointMeters - float3(0.0, 1.65, 0.0), float3(1.65, 1.65, 1.65), 0.045);
    const GpuColumnContextCell blockContext = buildCatalogFracturedBlockContext(geologicalUniforms.columnContext);

    StratigraphicHorizonSample syntheticHorizon;
    syntheticHorizon.hardness = 0.78;
    syntheticHorizon.brittleness = 0.85;
    syntheticHorizon.linearAlbedoRgb = frameUniforms.overrideLinearAlbedoAndRoughness.xyz;
    syntheticHorizon.roughness = frameUniforms.overrideLinearAlbedoAndRoughness.w;
    syntheticHorizon.primaryMatterClass = frameUniforms.specimenConfiguration.y;
    syntheticHorizon.secondaryMatterClass = frameUniforms.specimenConfiguration.y;
    syntheticHorizon.secondaryMatterBlend = 0.0;
    syntheticHorizon.stratigraphicBandPhase = evaluation.stratigraphicBandPhase;
    syntheticHorizon.partingSeamIntensity = 0.0;

    float fracturedDistance = baseCube;
    float fractureProximity = jointCache.centerWarpSample.faultProximity;
    if (jointCache.jointSetCount > 0u && jointCache.fractureApertureMeters > 1.0e-4 && abs(baseCube) < 12.0) {
        const float fractureGate = evaluateConjugateFractureGate(
            baseCube, blockContext, geologicalUniforms.recipe, jointCache.centerWarpSample, syntheticHorizon, 1.0);
        if (fractureGate > 1.0e-4) {
            const float3 warpedPoint =
                useLinearizedWarp
                    ? (chartPointMeters + evaluateLinearizedWarpOffsetMeters(
                                              jointCache.centerWarpSample.warpJacobian, offsetFromAnchorMeters))
                    : jointCache.centerWarpSample.warpedChartPointMeters;
            const float3 localWorldPointMeters =
                geologicalUniforms.grid.anchorWorldFractionAndSeedHigh.xyz +
                warpedPoint.x * geologicalUniforms.grid.chartEastWorldAndRadius.xyz +
                warpedPoint.y * geologicalUniforms.grid.chartUpWorldAndBandACutout.xyz +
                warpedPoint.z * geologicalUniforms.grid.chartSouthWorldAndBandAOuter.xyz;
            const float bevelMeters = max(geologicalUniforms.recipe.pass4And5Talus.y, 0.02);

            float proximityZero = 0.0;
            float maximumCreviceDepth = evaluatePrecomputedJointPlaneCreviceDepth(
                localWorldPointMeters, jointCache.planeZero, jointCache.fractureApertureMeters, bevelMeters,
                proximityZero);
            float maximumProximity = proximityZero;

            if (jointCache.jointSetCount >= 2u) {
                float proximityOne = 0.0;
                const float creviceOne = evaluatePrecomputedJointPlaneCreviceDepth(
                    localWorldPointMeters, jointCache.planeOne, jointCache.fractureApertureMeters * 0.88, bevelMeters,
                    proximityOne);
                maximumCreviceDepth = max(maximumCreviceDepth, creviceOne);
                maximumProximity = max(maximumProximity, proximityOne);
            }
            if (jointCache.jointSetCount >= 3u) {
                float proximityTwo = 0.0;
                const float creviceTwo = evaluatePrecomputedJointPlaneCreviceDepth(
                    localWorldPointMeters, jointCache.planeTwo, jointCache.fractureApertureMeters * 0.76, bevelMeters,
                    proximityTwo);
                maximumCreviceDepth = max(maximumCreviceDepth, creviceTwo);
                maximumProximity = max(maximumProximity, proximityTwo);
            }

            const float segmentBreak = saturate(
                jointCache.segmentBreakValueAndGradient.x +
                dot(jointCache.segmentBreakValueAndGradient.yzw, offsetFromAnchorMeters));
            fracturedDistance = baseCube + maximumCreviceDepth * fractureGate * segmentBreak;
            fractureProximity = saturate(max(fractureProximity, maximumProximity * fractureGate));
        }
    }

    evaluation.signedDistanceMeters = polynomialSmoothMax(fracturedDistance, -chartPointMeters.y, 0.02);
    evaluation.fractureProximity = fractureProximity;
    return evaluation;
}

CatalogPrimitiveEvaluation evaluateCatalogLightweightPrimitiveSpecimen(
    CatalogTurntableFrameUniforms frameUniforms, CatalogSpecimenGeologicalUniforms geologicalUniforms,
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
        float standingPrism = evaluateHexagonalPrismSignedDistanceMeters(tiltedStanding, 0.68, 1.95) - 0.012;
        const float obliqueBreakPlane =
            dot(chartPointMeters - float3(-0.28, 3.22, -0.12), normalize(float3(0.32, 1.0, -0.24)));
        standingPrism = polynomialSmoothMax(standingPrism, obliqueBreakPlane, 0.018);

        // Crisp tilted V-notch transverse cleavage crack with subtle lateral drum step (zero smooth torus ring).
        const float signedCrackDistance =
            chartPointMeters.y - 1.58 + 0.11 * standingPoint.x - 0.07 * standingPoint.z;
        const float regularizedCrackDistance = sqrt(signedCrackDistance * signedCrackDistance + 2.25e-6);
        const float vNotchFactor = saturate(1.0 - regularizedCrackDistance / 0.018);
        const float lateralDrumStep =
            lerp(-0.008, 0.009, smoothstep(-0.018, 0.018, signedCrackDistance)) *
            saturate(dot(normalize(tiltedStanding.xy + float2(1.0e-4, 0.0)), normalize(float2(0.82, -0.57))));
        standingPrism += 0.022 * vNotchFactor + lateralDrumStep;

        const float3 fallenOffset = chartPointMeters - float3(0.88, 0.56, 0.48);
        const float3 axisZ = normalize(float3(0.76, 0.14, 0.63));
        const float3 axisX = buildSafeOrthonormalTangent(axisZ, float3(0.0, 1.0, 0.0));
        const float3 axisY = cross(axisZ, axisX);
        const float3 fallenLocal = float3(dot(fallenOffset, axisX), dot(fallenOffset, axisY), dot(fallenOffset, axisZ));
        const float fallenSegment = evaluateHexagonalPrismSignedDistanceMeters(fallenLocal, 0.58, 0.88) - 0.012;
        evaluation.signedDistanceMeters =
            polynomialSmoothMax(min(standingPrism, fallenSegment), -chartPointMeters.y, 0.014);
        evaluation.fractureProximity = saturate(vNotchFactor * 0.88);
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
    }
    return evaluation;
}

CatalogPrimitiveEvaluation evaluateCatalogPrimitiveSpecimen(CatalogTurntableFrameUniforms frameUniforms,
                                                            CatalogSpecimenGeologicalUniforms geologicalUniforms,
                                                            float3 chartPointMeters) {
    const uint specimenKind = frameUniforms.specimenConfiguration.x;
    if (specimenKind == catalogSpecimenFacetedCliffBlock) {
        return evaluateCatalogFacetedCliffBlockWithCache(
            geologicalUniforms, chartPointMeters, makeEmptyFacetedCliffBlockCache());
    }
    if (specimenKind == catalogSpecimenFracturedMaterialBlock) {
        const GpuColumnContextCell blockContext = buildCatalogFracturedBlockContext(geologicalUniforms.columnContext);
        const CatalogConjugateJointCache jointCache = captureCatalogConjugateJointCache(
            geologicalUniforms.grid, chartPointMeters, blockContext, geologicalUniforms.recipe, false);
        return evaluateCatalogFracturedBlockFromCache(
            frameUniforms, geologicalUniforms, jointCache, chartPointMeters, float3(0.0, 0.0, 0.0), false);
    }
    return evaluateCatalogLightweightPrimitiveSpecimen(frameUniforms, geologicalUniforms, chartPointMeters);
}
