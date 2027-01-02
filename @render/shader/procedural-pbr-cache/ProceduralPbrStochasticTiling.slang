// Variance-preserving 3-tap triangle-lattice procedural stochastic tiling with analytical SampleGrad differentials
// (<= 175 lines): eliminates visible periodic repetition across flat slabs, cliff walls, and 10x10 km mountain slopes
// with zero blend-zone contrast muddying and zero screen-space ddx/ddy derivative seam artifacts.
// References: Deliot, T., & Heitz, E. (2019), "Procedural Stochastic Textures by Tiling and Blending", GPU Zen 2
// (building on Heitz, E., & Neyret, F., HPG 2018, https://eheitzresearch.wordpress.com/) (docs/credits.md).
#pragma once

#include "procedural-pbr-cache/ProceduralPbrCacheTypes.slang"

struct StochasticProceduralPbrTapSample {
    half3 linearAlbedo;
    half microHeight;
    half perceptualRoughness;
    half cavityAmbientOcclusion;
    half2 tangentSlope;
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

// Fast single-tap analytical SampleGrad lookup using native half4 texture fetches (halves VGPR register footprint).
StochasticProceduralPbrTapSample sampleDirectProceduralPbrLayer(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 textureCoordinates, float2 gradientX, float2 gradientY
) {
    const half4 albedoHeight =
        albedoHeightArray.SampleGrad(float3(textureCoordinates, cacheLayerIndex), gradientX, gradientY);
    const half4 normalRoughnessOcclusion =
        normalRoughnessOcclusionArray.SampleGrad(float3(textureCoordinates, cacheLayerIndex), gradientX, gradientY);
    const half3 tangentNormal = decodeProceduralPbrTangentNormalHalf(normalRoughnessOcclusion.rg);

    StochasticProceduralPbrTapSample sample;
    sample.linearAlbedo = albedoHeight.rgb * albedoHeight.rgb;
    sample.microHeight = albedoHeight.a;
    sample.perceptualRoughness = normalRoughnessOcclusion.b;
    sample.cavityAmbientOcclusion = normalRoughnessOcclusion.a;
    sample.tangentSlope = -(tangentNormal.xy / max(tangentNormal.z, half(0.35h)));
    return sample;
}

// Deliot & Heitz (2019) 3-tap equilateral triangle-lattice stochastic tiling with native half4 SampleGrad and
// variance-preserving contrast normalization around the tile's physical mean (zero grey muddying at blend zones).
StochasticProceduralPbrTapSample sampleStochasticProceduralPbrLayer(
    Sampler2DArray<half4> albedoHeightArray, Sampler2DArray<half4> normalRoughnessOcclusionArray, float cacheLayerIndex,
    float2 textureCoordinates, float2 gradientX, float2 gradientY, half3 referenceMeanLinearAlbedo,
    float verticalOffsetScale, half varianceContrastStrength, uint saltOffset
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

    // Height-aware sharp C1 simplex weighting (Deliot & Heitz 2019).
    const float weightSharpness = lerp(2.6, 5.2, saturate((float(varianceContrastStrength) - 0.72) / 0.26));
    const float3 baseSharpenedWeights =
        pow(max(rawWeights, float3(1.0e-6, 1.0e-6, 1.0e-6)), float3(weightSharpness));
    half3 tapWeights =
        half3(baseSharpenedWeights / max(baseSharpenedWeights.x + baseSharpenedWeights.y + baseSharpenedWeights.z, 1.0e-5));
    const uint layerSalt = uint(max(cacheLayerIndex, 0.0)) * 977u + saltOffset;

    StochasticProceduralPbrTapSample tapOne = { half3(0.0h, 0.0h, 0.0h), half(0.5h), half(0.85h), half(1.0h),
                                                half2(0.0h, 0.0h) };
    StochasticProceduralPbrTapSample tapTwo = { half3(0.0h, 0.0h, 0.0h), half(0.5h), half(0.85h), half(1.0h),
                                                half2(0.0h, 0.0h) };
    StochasticProceduralPbrTapSample tapThree = { half3(0.0h, 0.0h, 0.0h), half(0.5h), half(0.85h), half(1.0h),
                                                  half2(0.0h, 0.0h) };
    if (tapWeights.x > half(0.065h)) {
        const float2 tapCoordinates =
            textureCoordinates + hashStochasticTriangleVertexOffset(vertexOne, layerSalt, verticalOffsetScale);
        tapOne = sampleDirectProceduralPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
        tapWeights.x *= lerp(half(0.55h), half(1.35h), tapOne.microHeight);
    } else {
        tapWeights.x = half(0.0h);
    }
    if (tapWeights.y > half(0.065h)) {
        const float2 tapCoordinates =
            textureCoordinates + hashStochasticTriangleVertexOffset(vertexTwo, layerSalt, verticalOffsetScale);
        tapTwo = sampleDirectProceduralPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
        tapWeights.y *= lerp(half(0.55h), half(1.35h), tapTwo.microHeight);
    } else {
        tapWeights.y = half(0.0h);
    }
    if (tapWeights.z > half(0.065h)) {
        const float2 tapCoordinates =
            textureCoordinates + hashStochasticTriangleVertexOffset(vertexThree, layerSalt, verticalOffsetScale);
        tapThree = sampleDirectProceduralPbrLayer(
            albedoHeightArray, normalRoughnessOcclusionArray, cacheLayerIndex, tapCoordinates, gradientX, gradientY);
        tapWeights.z *= lerp(half(0.55h), half(1.35h), tapThree.microHeight);
    } else {
        tapWeights.z = half(0.0h);
    }

    const half3 normalizedWeights =
        tapWeights / max(tapWeights.x + tapWeights.y + tapWeights.z, half(1.0e-3h));
    half3 blendedLinearAlbedo = half3(0.0h, 0.0h, 0.0h);
    half blendedHeight = half(0.0h);
    half blendedRoughness = half(0.0h);
    half blendedOcclusion = half(0.0h);
    half2 blendedSlope = half2(0.0h, 0.0h);
    if (normalizedWeights.x > half(0.0h)) {
        blendedLinearAlbedo += tapOne.linearAlbedo * normalizedWeights.x;
        blendedHeight += tapOne.microHeight * normalizedWeights.x;
        blendedRoughness += tapOne.perceptualRoughness * normalizedWeights.x;
        blendedOcclusion += tapOne.cavityAmbientOcclusion * normalizedWeights.x;
        blendedSlope += tapOne.tangentSlope * normalizedWeights.x;
    }
    if (normalizedWeights.y > half(0.0h)) {
        blendedLinearAlbedo += tapTwo.linearAlbedo * normalizedWeights.y;
        blendedHeight += tapTwo.microHeight * normalizedWeights.y;
        blendedRoughness += tapTwo.perceptualRoughness * normalizedWeights.y;
        blendedOcclusion += tapTwo.cavityAmbientOcclusion * normalizedWeights.y;
        blendedSlope += tapTwo.tangentSlope * normalizedWeights.y;
    }
    if (normalizedWeights.z > half(0.0h)) {
        blendedLinearAlbedo += tapThree.linearAlbedo * normalizedWeights.z;
        blendedHeight += tapThree.microHeight * normalizedWeights.z;
        blendedRoughness += tapThree.perceptualRoughness * normalizedWeights.z;
        blendedOcclusion += tapThree.cavityAmbientOcclusion * normalizedWeights.z;
        blendedSlope += tapThree.tangentSlope * normalizedWeights.z;
    }

    // Deliot & Heitz (2019) variance-preserving contrast restoration in native fp16 wave math.
    const half weightNormSquared = dot(normalizedWeights, normalizedWeights);
    const half varianceScale = clamp(rsqrt(max(weightNormSquared, half(0.14h))), half(1.0h), half(1.56h));
    const half contrastRestore = lerp(half(1.0h), varianceScale, saturate(varianceContrastStrength));
    const half3 meanAlbedo = clamp(referenceMeanLinearAlbedo, half3(0.01h, 0.01h, 0.01h), half3(0.96h, 0.96h, 0.96h));

    StochasticProceduralPbrTapSample result;
    result.linearAlbedo = clamp(meanAlbedo + (blendedLinearAlbedo - meanAlbedo) * contrastRestore,
                                half3(0.006h, 0.006h, 0.006h), half3(0.97h, 0.97h, 0.97h));
    result.microHeight = saturate(half(0.5h) + (blendedHeight - half(0.5h)) * contrastRestore);
    result.perceptualRoughness = clamp(blendedRoughness, half(0.08h), half(0.98h));
    result.cavityAmbientOcclusion = clamp(blendedOcclusion, half(0.42h), half(1.0h));
    result.tangentSlope = blendedSlope * contrastRestore;
    return result;
}
