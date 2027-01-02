// Smooth 4-corner bilinear and cross-ring recipe mantle blender eliminating nearest-neighbor block staircases
// whenever ColumnContextClipmap corners straddle distinct archetype recipes (zero overhead on uniform regions).
#pragma once

#include "sparse-sdf/SparseSdfClipmapSampling.slang"

void accumulateFourCornerRecipeMantleFields(GeologicalStackRecipeBuffer stackRecipes, uint4 packedMetadataCorners,
                                            float4 bilinearWeights, uint centerRecipeIndex,
                                            GpuGeologicalStackRecipe centerRecipe, out float4 pass2HorizonsOut,
                                            out float4 pass4And5TalusOut, out float4 pass5SoilOut,
                                            out float4 pass5CryosphereOut, out float4 pass4FacetedAndMegablocksOut) {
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
    pass2HorizonsOut = float4(0.0, 0.0, 0.0, 0.0);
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
        pass2HorizonsOut += cornerRecipe.pass2Horizons * cornerWeight;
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
    float4 fineHorizons;
    float4 fineTalus;
    float4 fineSoil;
    float4 fineCryosphere;
    float4 fineFaceted;
    accumulateFourCornerRecipeMantleFields(stackRecipes, finePackedMetadata, fineBilinearWeights, centerRecipeIndex,
                                           recipeInOut, fineHorizons, fineTalus, fineSoil, fineCryosphere, fineFaceted);
    if (coarseRingBlendWeight > 1.0e-4) {
        float4 coarseHorizons;
        float4 coarseTalus;
        float4 coarseSoil;
        float4 coarseCryosphere;
        float4 coarseFaceted;
        accumulateFourCornerRecipeMantleFields(stackRecipes, coarsePackedMetadata, coarseBilinearWeights,
                                               centerRecipeIndex, recipeInOut, coarseHorizons, coarseTalus, coarseSoil,
                                               coarseCryosphere, coarseFaceted);
        const float coarseWeight = saturate(coarseRingBlendWeight);
        fineHorizons = lerp(fineHorizons, coarseHorizons, coarseWeight);
        fineTalus = lerp(fineTalus, coarseTalus, coarseWeight);
        fineSoil = lerp(fineSoil, coarseSoil, coarseWeight);
        fineCryosphere = lerp(fineCryosphere, coarseCryosphere, coarseWeight);
        fineFaceted = lerp(fineFaceted, coarseFaceted, coarseWeight);
    }
    recipeInOut.pass2Horizons = fineHorizons;
    recipeInOut.pass4And5Talus = fineTalus;
    recipeInOut.pass5Soil = fineSoil;
    recipeInOut.pass5Cryosphere = fineCryosphere;
    recipeInOut.pass4FacetedAndMegablocks = fineFaceted;
}

// Exact 4-corner bucket aggregator for continuous matter-class weights: merges identical corner classes first, then
// selects the true top-2 classes with guaranteed dominantWeight >= runnerUpWeight for all corner permutations.
void resolveFourCornerTopTwoMatterClasses(uint cornerClasses[4], float cornerWeights[4], out uint dominantClassOut,
                                          out float dominantWeightOut, out uint runnerUpClassOut,
                                          out float runnerUpWeightOut) {
    uint bucketClasses[4] = {cornerClasses[0], cornerClasses[1], cornerClasses[2], cornerClasses[3]};
    float bucketWeights[4] = {max(cornerWeights[0], 0.0), max(cornerWeights[1], 0.0), max(cornerWeights[2], 0.0),
                              max(cornerWeights[3], 0.0)};
    [unroll]
    for (uint sourceIndex = 1u; sourceIndex < 4u; ++sourceIndex) {
        if (bucketWeights[sourceIndex] <= 1.0e-5) {
            continue;
        }
        [unroll]
        for (uint targetIndex = 0u; targetIndex < 4u; ++targetIndex) {
            if (targetIndex < sourceIndex && bucketWeights[targetIndex] > 1.0e-5 &&
                bucketClasses[targetIndex] == bucketClasses[sourceIndex]) {
                bucketWeights[targetIndex] += bucketWeights[sourceIndex];
                bucketWeights[sourceIndex] = 0.0;
                break;
            }
        }
    }

    dominantClassOut = bucketClasses[0];
    dominantWeightOut = 0.0;
    runnerUpClassOut = bucketClasses[0];
    runnerUpWeightOut = 0.0;
    [unroll]
    for (uint bucketIndex = 0u; bucketIndex < 4u; ++bucketIndex) {
        const float bucketWeight = bucketWeights[bucketIndex];
        if (bucketWeight <= 1.0e-5) {
            continue;
        }
        if (bucketWeight > dominantWeightOut) {
            runnerUpClassOut = dominantClassOut;
            runnerUpWeightOut = dominantWeightOut;
            dominantClassOut = bucketClasses[bucketIndex];
            dominantWeightOut = bucketWeight;
        } else if (bucketWeight > runnerUpWeightOut) {
            runnerUpClassOut = bucketClasses[bucketIndex];
            runnerUpWeightOut = bucketWeight;
        }
    }
}
