// Local 3D landform diorama evaluator wiring 100% production VolumeStackEvaluate.slang SDF for catalog baking/resolve.
#pragma once

#include "sparse-sdf/VolumeStackEvaluate.slang"
#include "CatalogTurntableGeologicalSchema.slang"

float evaluateCatalogLandformSignedDistanceMeters(CatalogTurntableFrameUniforms frameUniforms,
                                                  CatalogSpecimenGeologicalUniforms geologicalUniforms,
                                                  VolumeStackStratigraphyBuffer stratigraphyRecords,
                                                  CatalogLandformMacroSample macroSample, float3 chartPointMeters,
                                                  float filterWidthMeters) {
    const uint specimenKind = frameUniforms.specimenConfiguration.x;
    const GpuColumnContextCell localContext =
        buildLocalLandformColumnContext(geologicalUniforms.columnContext, macroSample, specimenKind);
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
