#pragma once

// Spatiotemporal Triangular-PDF Blue-Noise Dithering right before final 8-bit sRGB swapchain quantization:
// - Periodic 64x64 Void-and-Cluster isotropic blue-noise lookup (Ulichney 1993)
// - Roberts (2018) R2 quasirandom 2D toroidal tile translation per frame (preserves exact blue-noise FFT spectrum)
// - Monotonic inverse-CDF triangular PDF remapping in [-1, +1] LSB (Lipshitz, Wannamaker & Vanderkooy 1992;
//   Gjol & Svendsen 2016) eliminating both 8-bit stair-step banding and RPDF noise-floor modulation
// - Exact analytical near-endpoint amplitude scaling preserving strict 0.0 black and 1.0 white with zero bias
// See docs/credits.md.

static const uint blueNoiseDitherTileDimension = 64u;
static const uint blueNoiseDitherTileMask = 63u;
static const float blueNoiseDitherInverseTileDimension = 1.0 / 64.0;
static const float blueNoiseDitherInverseQuantizationLevels = 1.0 / 255.0;

// Roberts (2018) R2 quasirandom additive steps derived from the plastic constant phi_2 (x^3 = x + 1):
// alpha_1 = 1 / phi_2, alpha_2 = 1 / phi_2^2.
static const float robertsR2CoordinateStepX = 0.7548776662466927;
static const float robertsR2CoordinateStepY = 0.5698402909980532;

uint2 computeBlueNoiseDitherTileOffset(uint frameIndex) {
    const float wrappedFrameIndex = float(frameIndex & 4095u);
    const float2 normalizedShift =
        frac(float2(wrappedFrameIndex * robertsR2CoordinateStepX, wrappedFrameIndex * robertsR2CoordinateStepY));
    return uint2(floor(normalizedShift * float(blueNoiseDitherTileDimension))) &
           uint2(blueNoiseDitherTileMask, blueNoiseDitherTileMask);
}

// Monotonic inverse-CDF mapping from uniform u in [0, 1] to symmetric triangular PDF on [-1, +1]
// with density p(t) = 1 - |t|. Continuity and monotonicity preserve the 2D blue-noise high-pass spectrum.
float remapUniformToTriangularDistribution(float uniformSample) {
    const float centeredUniform = saturate(uniformSample) * 2.0 - 1.0;
    const float triangularMagnitude = 1.0 - sqrt(max(1.0 - abs(centeredUniform), 0.0));
    return centeredUniform < 0.0 ? -triangularMagnitude : triangularMagnitude;
}

// Exact endpoint amplitude a(d) = (1 + sqrt(2*d)) / 2 for d = min(255*s, 255*(1-s)) in (0, 0.5),
// 0.0 at exact endpoints d == 0.0, and 1.0 across all interior levels [0.5/255, 254.5/255]:
// guarantees E[round(255 * saturate(s + a*t/255))] == 255*s across the full [0, 1] range while
// keeping true black (0.0) strictly 0 and pure white (1.0) strictly 255.
float3 computeTriangularDitherEndpointAmplitude(float3 encodedSrgb) {
    const float3 quantizationLevel = encodedSrgb * 255.0;
    const float3 endpointDistance = min(quantizationLevel, 255.0 - quantizationLevel);
    const float3 smoothAmplitude = 0.5 + 0.5 * sqrt(saturate(endpointDistance * 2.0));
    return select(endpointDistance > float3(0.0, 0.0, 0.0), smoothAmplitude, float3(0.0, 0.0, 0.0));
}

float3 applyTriangularBlueNoiseDitherToSrgb(float3 encodedSrgb, float2 clipPositionPixels,
                                            Sampler2D<half4> blueNoiseDitherTexture, uint frameIndex,
                                            bool ditherEnabled) {
    const float3 clampedSrgb = saturate(encodedSrgb);
    if (!ditherEnabled) {
        return clampedSrgb;
    }
    const uint2 pixelCoordinate = uint2(floor(max(clipPositionPixels, float2(0.0, 0.0))));
    const uint2 wrappedTexelCoordinate =
        (pixelCoordinate + computeBlueNoiseDitherTileOffset(frameIndex)) &
        uint2(blueNoiseDitherTileMask, blueNoiseDitherTileMask);
    const float2 sampleTextureCoordinate =
        (float2(wrappedTexelCoordinate) + 0.5) * blueNoiseDitherInverseTileDimension;
    const float rawBlueNoiseSample = float(blueNoiseDitherTexture.SampleLevel(sampleTextureCoordinate, 0.0).r);
    const float centeredUniformSample = rawBlueNoiseSample * (255.0 / 256.0) + (0.5 / 256.0);
    const float triangularOffset = remapUniformToTriangularDistribution(centeredUniformSample);
    const float3 endpointAmplitude = computeTriangularDitherEndpointAmplitude(clampedSrgb);
    return saturate(clampedSrgb + (triangularOffset * endpointAmplitude) * blueNoiseDitherInverseQuantizationLevels);
}
