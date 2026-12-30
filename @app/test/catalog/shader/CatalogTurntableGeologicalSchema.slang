// Single-owner geological uniform schema shared across catalog bake, raymarch, primitive, and resolve shaders.
#pragma once

#include "sparse-sdf/SparseSdfSharedTypes.slang"
#include "CatalogTurntableLandformEnvelope.slang"

// Matches C++ CatalogSpecimenGeologicalUniforms (768 bytes, 48 x 16B std140).
struct CatalogSpecimenGeologicalUniforms {
    SparseSdfGridUniforms grid;
    GpuColumnContextCell columnContext;
    GpuGeologicalStackRecipe recipe;
};

GpuColumnContextCell buildLocalLandformColumnContext(GpuColumnContextCell baseContext,
                                                     CatalogLandformMacroSample macroSample,
                                                     uint specimenKind = 0u) {
    GpuColumnContextCell localContext = baseContext;
    localContext.elevationAndWater.x = macroSample.solidBedElevationMeters;
    // Keep standing prismatic column outcrop above the gentle-talus log threshold everywhere so zero tumbled logs
    // stab into standing pipes and the summit spire stays 100% crisp without flat-cap melting.
    localContext.elevationAndWater.w = specimenKind == catalogSpecimenPrismaticColumnCluster
                                           ? max(macroSample.slopeGradient, 0.85)
                                           : macroSample.slopeGradient;
    return localContext;
}
