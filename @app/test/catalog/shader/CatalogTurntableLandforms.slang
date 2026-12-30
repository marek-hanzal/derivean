// Local 3D landform diorama macro envelopes and 100% production VolumeStackEvaluate.slang SDF evaluator.
#pragma once

#include "sparse-sdf/VolumeStackEvaluate.slang"
#include "CatalogTurntableFrameTypes.slang"

// Matches C++ CatalogSpecimenGeologicalUniforms (768 bytes, 48 x 16B std140).
struct CatalogSpecimenGeologicalUniforms {
    SparseSdfGridUniforms grid;
    GpuColumnContextCell columnContext;
    GpuGeologicalStackRecipe recipe;
};

struct CatalogLandformMacroSample {
    float solidBedElevationMeters;
    float2 terrainGradientHorizontal;
    float slopeGradient;
};

CatalogLandformMacroSample evaluateCatalogLandformMacroHeight(uint specimenKind, float2 horizontalMeters) {
    CatalogLandformMacroSample macroSample;
    macroSample.solidBedElevationMeters = 1.5;
    macroSample.terrainGradientHorizontal = float2(0.0, 0.0);
    macroSample.slopeGradient = 0.0;

    if (specimenKind == catalogSpecimenSandstonePillarTower) {
        const float2 shifted = horizontalMeters + float2(0.45 * sin(horizontalMeters.y * 0.24),
                                                         0.35 * cos(horizontalMeters.x * 0.22));
        const float radius = length(shifted);
        const float2 radialUnit = radius > 1.0e-4 ? (shifted / radius) : float2(1.0, 0.0);
        const float clampedArgument = clamp((radius - 4.7) * 0.72, -14.0, 14.0);
        const float sigmoid = 1.0 / (1.0 + exp(clampedArgument));
        const float towerSlopeRadial = -16.2 * 0.72 * sigmoid * (1.0 - sigmoid);
        macroSample.solidBedElevationMeters = 2.0 + 16.2 * sigmoid - 0.10 * radius;
        macroSample.terrainGradientHorizontal = radialUnit * (towerSlopeRadial - 0.10);
    } else if (specimenKind == catalogSpecimenPrismaticColumnCluster) {
        const float2 shifted = horizontalMeters - float2(-1.4, -0.8);
        const float2 scaled = float2(shifted.x / 9.2, shifted.y / 7.8);
        const float gaussian = exp(-dot(scaled, scaled) * 1.15);
        const float tiltRamp = -0.18 * shifted.x + 0.12 * shifted.y;
        macroSample.solidBedElevationMeters = 1.4 + 10.6 * gaussian + clamp(tiltRamp, -1.6, 1.6);
        macroSample.terrainGradientHorizontal =
            float2(-10.6 * gaussian * 2.30 * scaled.x / 9.2 - 0.18,
                   -10.6 * gaussian * 2.30 * scaled.y / 7.8 + 0.12);
    } else if (specimenKind == catalogSpecimenStratifiedCanyonWall) {
        const float curveOffset = 2.6 * cos(horizontalMeters.x * 0.14);
        const float cliffCoordinate = -(horizontalMeters.y - curveOffset);
        const float mainWall = 1.0 / (1.0 + exp(-clamp((cliffCoordinate + 1.2) * 0.44, -14.0, 14.0)));
        const float upperBench = 1.0 / (1.0 + exp(-clamp((cliffCoordinate - 4.8) * 0.72, -14.0, 14.0)));
        macroSample.solidBedElevationMeters = 1.8 + 10.8 * mainWall + 4.4 * upperBench;
        const float derivativeWall =
            10.8 * 0.44 * mainWall * (1.0 - mainWall) + 4.4 * 0.72 * upperBench * (1.0 - upperBench);
        macroSample.terrainGradientHorizontal =
            float2(derivativeWall * (-2.6 * 0.14 * sin(horizontalMeters.x * 0.14)), -derivativeWall);
    } else if (specimenKind == catalogSpecimenRockyRidgeArch) {
        const float crossAxis = horizontalMeters.y + 0.8 * sin(horizontalMeters.x * 0.16);
        const float alongDecay = exp(-(horizontalMeters.x * horizontalMeters.x) / 145.0);
        const float finProfile = exp(-(crossAxis * crossAxis) / 18.0);
        macroSample.solidBedElevationMeters = 1.6 + 15.4 * finProfile * (0.28 + 0.72 * alongDecay);
        const float crossDerivative = -2.0 * crossAxis / 18.0;
        const float alongDerivativeX = -2.0 * horizontalMeters.x / 145.0;
        const float curveDerivativeX = 0.8 * 0.16 * cos(horizontalMeters.x * 0.16);
        const float heightFactor = 15.4 * finProfile;
        const float finModulation = 0.28 + 0.72 * alongDecay;
        macroSample.terrainGradientHorizontal = float2(
            heightFactor * (finModulation * crossDerivative * curveDerivativeX + 0.72 * alongDecay * alongDerivativeX),
            heightFactor * finModulation * crossDerivative);
    }

    macroSample.slopeGradient = length(macroSample.terrainGradientHorizontal);
    return macroSample;
}

GpuColumnContextCell buildLocalLandformColumnContext(GpuColumnContextCell baseContext,
                                                     CatalogLandformMacroSample macroSample) {
    GpuColumnContextCell localContext = baseContext;
    localContext.elevationAndWater.x = macroSample.solidBedElevationMeters;
    localContext.elevationAndWater.w = macroSample.slopeGradient;
    return localContext;
}

float evaluateCatalogNaturalArchApertureMeters(float3 chartPointMeters) {
    const float halfSpanMeters = 4.3;
    const float halfHeightMeters = 4.1;
    const float heightInArch = chartPointMeters.y - 1.75;
    const float normalizedHorizontal = chartPointMeters.x / halfSpanMeters;
    const float normalizedVertical = (heightInArch - halfHeightMeters * 0.78) / halfHeightMeters;
    const float vaultCrossSection =
        (sqrt(normalizedHorizontal * normalizedHorizontal + normalizedVertical * normalizedVertical) - 1.0) *
        min(halfSpanMeters, halfHeightMeters);
    return max(max(vaultCrossSection, -heightInArch), abs(chartPointMeters.z) - 9.0);
}

float evaluateCatalogLandformSignedDistanceMeters(CatalogTurntableFrameUniforms frameUniforms,
                                                  CatalogSpecimenGeologicalUniforms geologicalUniforms,
                                                  VolumeStackStratigraphyBuffer stratigraphyRecords,
                                                  CatalogLandformMacroSample macroSample, float3 chartPointMeters,
                                                  float filterWidthMeters) {
    const uint specimenKind = frameUniforms.specimenConfiguration.x;
    const GpuColumnContextCell localContext =
        buildLocalLandformColumnContext(geologicalUniforms.columnContext, macroSample);
    float landformDistance = evaluateVolumeStackSignedDistanceMeters(
        geologicalUniforms.grid, chartPointMeters, localContext, geologicalUniforms.recipe, stratigraphyRecords, 0u,
        filterWidthMeters, 1.0, macroSample.terrainGradientHorizontal);
    if (specimenKind == catalogSpecimenRockyRidgeArch) {
        landformDistance =
            polynomialSmoothMax(landformDistance, -evaluateCatalogNaturalArchApertureMeters(chartPointMeters), 0.48);
    }
    const float cutoutBox = evaluateRoundedBoxSignedDistanceMeters(
        chartPointMeters - frameUniforms.specimenCenterOffsetAndBaseElevation.xyz,
        frameUniforms.specimenHalfExtentsAndDetailScale.xyz, 0.05);
    return polynomialSmoothMax(landformDistance, cutoutBox, 0.035);
}
