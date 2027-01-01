// Smooth 4-corner bilinear and cross-ring recipe mantle blender eliminating nearest-neighbor block staircases
// whenever ColumnContextClipmap corners straddle distinct archetype recipes (zero overhead on uniform regions).
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"

void accumulateFourCornerRecipeMantleFields(GeologicalStackRecipeBuffer stackRecipes, uint4 packedMetadataCorners,
                                            float4 bilinearWeights, uint centerRecipeIndex,
                                            GpuGeologicalStackRecipe centerRecipe, out float4 pass4And5TalusOut,
                                            out float4 pass5SoilOut, out float4 pass5CryosphereOut,
                                            out float4 pass4FacetedAndMegablocksOut) {
    const uint cornerRecipeIndices[4] = {
        packedMetadataCorners.x & 0x3FFu,
        packedMetadataCorners.y & 0x3FFu,
        packedMetadataCorners.z & 0x3FFu,
        packedMetadataCorners.w & 0x3FFu,
    };
    const float cornerWeights[4] = {
        bilinearWeights.x,
        bilinearWeights.y,
        bilinearWeights.z,
        bilinearWeights.w,
    };
    pass4And5TalusOut = float4(0.0, 0.0, 0.0, 0.0);
    pass5SoilOut = float4(0.0, 0.0, 0.0, 0.0);
    pass5CryosphereOut = float4(0.0, 0.0, 0.0, 0.0);
    pass4FacetedAndMegablocksOut = float4(0.0, 0.0, 0.0, 0.0);
    [unroll]
    for (uint cornerIndex = 0u; cornerIndex < 4u; ++cornerIndex) {
        const float cornerWeight = cornerWeights[cornerIndex];
        if (cornerWeight <= 1.0e-5) {
            continue;
        }
        const uint cornerRecipeIndex = cornerRecipeIndices[cornerIndex];
        const GpuGeologicalStackRecipe cornerRecipe =
            cornerRecipeIndex == centerRecipeIndex
                ? centerRecipe
                : loadGeologicalStackRecipeFromBuffer(stackRecipes, cornerRecipeIndex);
        pass4And5TalusOut += cornerRecipe.pass4And5Talus * cornerWeight;
        pass5SoilOut += cornerRecipe.pass5Soil * cornerWeight;
        pass5CryosphereOut += cornerRecipe.pass5Cryosphere * cornerWeight;
        pass4FacetedAndMegablocksOut += cornerRecipe.pass4FacetedAndMegablocks * cornerWeight;
    }
}

void blendRecipeMantleFieldsAcrossCorners(GeologicalStackRecipeBuffer stackRecipes, uint4 finePackedMetadata,
                                          float4 fineBilinearWeights, uint4 coarsePackedMetadata,
                                          float4 coarseBilinearWeights, float coarseRingBlendWeight,
                                          uint centerRecipeIndex, inout GpuGeologicalStackRecipe recipeInOut) {
    float4 fineTalus;
    float4 fineSoil;
    float4 fineCryosphere;
    float4 fineFaceted;
    accumulateFourCornerRecipeMantleFields(stackRecipes, finePackedMetadata, fineBilinearWeights, centerRecipeIndex,
                                           recipeInOut, fineTalus, fineSoil, fineCryosphere, fineFaceted);
    if (coarseRingBlendWeight > 1.0e-4) {
        float4 coarseTalus;
        float4 coarseSoil;
        float4 coarseCryosphere;
        float4 coarseFaceted;
        accumulateFourCornerRecipeMantleFields(stackRecipes, coarsePackedMetadata, coarseBilinearWeights,
                                               centerRecipeIndex, recipeInOut, coarseTalus, coarseSoil,
                                               coarseCryosphere, coarseFaceted);
        const float coarseWeight = saturate(coarseRingBlendWeight);
        fineTalus = lerp(fineTalus, coarseTalus, coarseWeight);
        fineSoil = lerp(fineSoil, coarseSoil, coarseWeight);
        fineCryosphere = lerp(fineCryosphere, coarseCryosphere, coarseWeight);
        fineFaceted = lerp(fineFaceted, coarseFaceted, coarseWeight);
    }
    recipeInOut.pass4And5Talus = fineTalus;
    recipeInOut.pass5Soil = fineSoil;
    recipeInOut.pass5Cryosphere = fineCryosphere;
    recipeInOut.pass4FacetedAndMegablocks = fineFaceted;
}

// Accumulates top-2 continuous matter-class weights across 4 bilinear corners so material transitions feed smooth
// [0..1] secondaryMatterBlend into deferred Height-Blend instead of hard nearest-cell class jumps.
void accumulateCornerMatterClassWeight(uint candidateClass, float candidateWeight, inout uint dominantClassInOut,
                                       inout float dominantWeightInOut, inout uint runnerUpClassInOut,
                                       inout float runnerUpWeightInOut) {
    if (candidateWeight <= 1.0e-5) {
        return;
    }
    if (dominantWeightInOut <= 1.0e-5 || candidateClass == dominantClassInOut) {
        dominantClassInOut = candidateClass;
        dominantWeightInOut += candidateWeight;
    } else if (runnerUpWeightInOut <= 1.0e-5 || candidateClass == runnerUpClassInOut) {
        runnerUpClassInOut = candidateClass;
        runnerUpWeightInOut += candidateWeight;
        if (runnerUpWeightInOut > dominantWeightInOut) {
            const uint swappedClass = dominantClassInOut;
            const float swappedWeight = dominantWeightInOut;
            dominantClassInOut = runnerUpClassInOut;
            dominantWeightInOut = runnerUpWeightInOut;
            runnerUpClassInOut = swappedClass;
            runnerUpWeightInOut = swappedWeight;
        }
    } else if (candidateWeight > runnerUpWeightInOut) {
        runnerUpClassInOut = candidateClass;
        runnerUpWeightInOut = candidateWeight;
    }
}
