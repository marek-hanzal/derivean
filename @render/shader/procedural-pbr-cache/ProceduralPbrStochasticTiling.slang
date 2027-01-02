// Variance-preserving 3-tap triangle-lattice procedural stochastic tiling with analytical SampleGrad differentials
// (<= 175 lines): eliminates visible periodic repetition across flat slabs, cliff walls, and 10x10 km mountain slopes
// with zero blend-zone contrast muddying and zero screen-space ddx/ddy derivative seam artifacts.
// References: Deliot, T., & Heitz, E. (2019), "Procedural Stochastic Textures by Tiling and Blending", GPU Zen 2
// (building on Heitz, E., & Neyret, F., HPG 2018, https://eheitzresearch.wordpress.com/) (docs/credits.md).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"

struct StochasticProceduralPbrTapSample {
    float3 linearAlbedo;
    float microHeight;
    float perceptualRoughness;
    float cavityAmbientOcclusion;
    float2 tangentSlope;
};

float2 hashStochasticTriangleVertexOffset(int2 triangleVertex, uint layerSalt, float verticalOffsetScale) {
    const uint2 biasedVertex = asuint(triangleVertex + int2(0x40000, 0x40000));
    uint3 state = uint3(biasedVertex.x, biasedVertex.y, layerSalt) * 1664525u + 1013904223u;
    state.x += state.y * state.z;
    state.y += state.z * state.x;
    state.z += state.x * state.y;
    state ^= state >> 16u;
    state.x += state.y * state.z;
    state.y += state.z * state.x;
    state.z += state.x * state.y;
    const float offsetU = float(state.z & 0xFFFFu) * (1.0 / 65535.0);
    const float offsetV = float((state.z >> 16u) & 0xFFFFu) * (1.0 / 65535.0) * saturate(verticalOffsetScale);
    return float2(offsetU, offsetV);
}

// Fast single-tap analytical SampleGrad lookup used for subtle low-weight background tiers.
StochasticProceduralPbrTapSample sampleDirectProceduralPbrLayer(
    Sampler2DArray albedoHeightArray, Sampler2DArray normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 textureCoordinates, float2 gradientX, float2 gradientY
) {
    const float4 albedoHeight =
        albedoHeightArray.SampleGrad(float3(textureCoordinates, cacheLayerIndex), gradientX, gradientY);
    const float4 normalRoughnessOcclusion =
        normalRoughnessOcclusionArray.SampleGrad(float3(textureCoordinates, cacheLayerIndex), gradientX, gradientY);
    const float3 tangentNormal = decodeProceduralPbrTangentNormal(normalRoughnessOcclusion.rg);

    StochasticProceduralPbrTapSample sample;
    sample.linearAlbedo = albedoHeight.rgb * albedoHeight.rgb;
    sample.microHeight = albedoHeight.a;
    sample.perceptualRoughness = normalRoughnessOcclusion.b;
    sample.cavityAmbientOcclusion = normalRoughnessOcclusion.a;
    sample.tangentSlope = -(tangentNormal.xy / max(tangentNormal.z, 0.35));
    return sample;
}

// Deliot & Heitz (2019) 3-tap equilateral triangle-lattice stochastic tiling with analytical SampleGrad and
// variance-preserving contrast normalization around the tile's physical mean (zero grey muddying at blend zones).
StochasticProceduralPbrTapSample sampleStochasticProceduralPbrLayer(
    Sampler2DArray albedoHeightArray, Sampler2DArray normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 textureCoordinates, float2 gradientX, float2 gradientY, float3 referenceMeanLinearAlbedo,
    float verticalOffsetScale, float varianceContrastStrength, uint saltOffset
) {
    // Simplex lattice scale ~1.732 keeps discrete cobbles, cracks, and crystals intact inside each triangle while
    // obliterating macroscopic repetition across arbitrary world spans.
    const float triangleLatticeScale = 1.7320508;
    const float2 scaledCoordinates = textureCoordinates * triangleLatticeScale;
    const float2 skewedCoordinates = float2(
        scaledCoordinates.x - 0.57735027 * scaledCoordinates.y,
        1.15470054 * scaledCoordinates.y);
    const float2 cellOrigin = floor(skewedCoordinates);
    const float2 cellFraction = skewedCoordinates - cellOrigin;
    const float fractionSum = cellFraction.x + cellFraction.y;

    int2 vertexOne;
    int2 vertexTwo;
    int2 vertexThree;
    float3 rawWeights;
    if (fractionSum < 1.0) {
        vertexOne = int2(cellOrigin);
        vertexTwo = vertexOne + int2(1, 0);
        vertexThree = vertexOne + int2(0, 1);
        rawWeights = float3(1.0 - fractionSum, cellFraction.x, cellFraction.y);
    } else {
        vertexOne = int2(cellOrigin) + int2(1, 1);
        vertexTwo = int2(cellOrigin) + int2(1, 0);
        vertexThree = int2(cellOrigin) + int2(0, 1);
        rawWeights = float3(fractionSum - 1.0, 1.0 - cellFraction.y, 1.0 - cellFraction.x);
    }

    // Height-aware sharp C1 simplex weighting (Deliot & Heitz 2019): narrows transition seams so discrete rounded
    // cobbles, polygonal mud cracks, and mineral crystals stay razor-sharp without double-exposed ghosting.
    const float weightSharpness = lerp(2.6, 5.2, saturate((varianceContrastStrength - 0.72) / 0.26));
    const float3 baseSharpenedWeights = pow(max(rawWeights, float3(0.0, 0.0, 0.0)), float3(weightSharpness));
    const float3 initialNormalizedWeights =
        baseSharpenedWeights / max(baseSharpenedWeights.x + baseSharpenedWeights.y + baseSharpenedWeights.z, 1.0e-5);
    const uint layerSalt = uint(max(cacheLayerIndex, 0.0)) * 977u + saltOffset;

    float3 tapWeights = initialNormalizedWeights;
    StochasticProceduralPbrTapSample tapOne = { float3(0.0), 0.5, 0.85, 1.0, float2(0.0) };
    StochasticProceduralPbrTapSample tapTwo = { float3(0.0), 0.5, 0.85, 1.0, float2(0.0) };
    StochasticProceduralPbrTapSample tapThree = { float3(0.0), 0.5, 0.85, 1.0, float2(0.0) };
    if (tapWeights.x > 0.065) {
        const float2 tapCoordinates =
            textureCoordinates + hashStochasticTriangleVertexOffset(vertexOne, layerSalt, verticalOffsetScale);
        tapOne = sampleDirectProceduralPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
        tapWeights.x *= lerp(0.55, 1.35, tapOne.microHeight);
    } else {
        tapWeights.x = 0.0;
    }
    if (tapWeights.y > 0.065) {
        const float2 tapCoordinates =
            textureCoordinates + hashStochasticTriangleVertexOffset(vertexTwo, layerSalt, verticalOffsetScale);
        tapTwo = sampleDirectProceduralPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
        tapWeights.y *= lerp(0.55, 1.35, tapTwo.microHeight);
    } else {
        tapWeights.y = 0.0;
    }
    if (tapWeights.z > 0.065) {
        const float2 tapCoordinates =
            textureCoordinates + hashStochasticTriangleVertexOffset(vertexThree, layerSalt, verticalOffsetScale);
        tapThree = sampleDirectProceduralPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
        tapWeights.z *= lerp(0.55, 1.35, tapThree.microHeight);
    } else {
        tapWeights.z = 0.0;
    }

    const float3 normalizedWeights = tapWeights / max(tapWeights.x + tapWeights.y + tapWeights.z, 1.0e-5);
    float3 blendedLinearAlbedo = float3(0.0, 0.0, 0.0);
    float blendedHeight = 0.0;
    float blendedRoughness = 0.0;
    float blendedOcclusion = 0.0;
    float2 blendedSlope = float2(0.0, 0.0);
    if (normalizedWeights.x > 0.0) {
        blendedLinearAlbedo += tapOne.linearAlbedo * normalizedWeights.x;
        blendedHeight += tapOne.microHeight * normalizedWeights.x;
        blendedRoughness += tapOne.perceptualRoughness * normalizedWeights.x;
        blendedOcclusion += tapOne.cavityAmbientOcclusion * normalizedWeights.x;
        blendedSlope += tapOne.tangentSlope * normalizedWeights.x;
    }
    if (normalizedWeights.y > 0.0) {
        blendedLinearAlbedo += tapTwo.linearAlbedo * normalizedWeights.y;
        blendedHeight += tapTwo.microHeight * normalizedWeights.y;
        blendedRoughness += tapTwo.perceptualRoughness * normalizedWeights.y;
        blendedOcclusion += tapTwo.cavityAmbientOcclusion * normalizedWeights.y;
        blendedSlope += tapTwo.tangentSlope * normalizedWeights.y;
    }
    if (normalizedWeights.z > 0.0) {
        blendedLinearAlbedo += tapThree.linearAlbedo * normalizedWeights.z;
        blendedHeight += tapThree.microHeight * normalizedWeights.z;
        blendedRoughness += tapThree.perceptualRoughness * normalizedWeights.z;
        blendedOcclusion += tapThree.cavityAmbientOcclusion * normalizedWeights.z;
        blendedSlope += tapThree.tangentSlope * normalizedWeights.z;
    }

    // Deliot & Heitz (2019) variance-preserving contrast restoration: rescale deviation around the tile mean by
    // 1 / sqrt(w1^2 + w2^2 + w3^2) so blended regions retain exact crystal/cobble/crack contrast with zero muddying.
    const float weightNormSquared = dot(normalizedWeights, normalizedWeights);
    const float varianceScale = clamp(rsqrt(max(weightNormSquared, 0.14)), 1.0, 1.56);
    const float contrastRestore = lerp(1.0, varianceScale, saturate(varianceContrastStrength));
    const float3 meanAlbedo = clamp(referenceMeanLinearAlbedo, float3(0.01), float3(0.96));

    StochasticProceduralPbrTapSample result;
    result.linearAlbedo = clamp(meanAlbedo + (blendedLinearAlbedo - meanAlbedo) * contrastRestore,
                                float3(0.006, 0.006, 0.006), float3(0.97, 0.97, 0.97));
    result.microHeight = saturate(0.5 + (blendedHeight - 0.5) * contrastRestore);
    result.perceptualRoughness = clamp(blendedRoughness, 0.08, 0.98);
    result.cavityAmbientOcclusion = clamp(blendedOcclusion, 0.42, 1.0);
    result.tangentSlope = blendedSlope * contrastRestore;
    return result;
}
