// Canonical Cigolle et al. (JCGT 2014) octahedral unit-vector encoding/decoding (snorm16x2 32-bit, unorm8x2,
// snorm8x2 16-bit) and overflow-safe fp16 (half) wave-math helpers shared across @render (strictly <= 250 lines).
// Reference: Cigolle, Donow, Evangelakos, Mara, McGuire & Meyer (2014), "A Survey of Efficient Representations for
// Independent Unit Vectors", JCGT 3(2), 1-30 (§2.2, Listings 1-2; docs/credits.md).
#pragma once

// Safe upper radiance ceiling below IEEE-754 binary16 finite maximum (65504.0) preventing Inf/NaN on solar photosphere
// or incandescent molten surfaces during half-precision shading, bloom, temporal blending, and tone mapping.
static const float maximumSafeHalfFloatRadiance = 65000.0;

float2 evaluateOctahedralSignNotZero(float2 coordinate) {
    return float2(coordinate.x >= 0.0 ? 1.0 : -1.0, coordinate.y >= 0.0 ? 1.0 : -1.0);
}

half2 evaluateOctahedralSignNotZeroHalf(half2 coordinate) {
    return half2(coordinate.x >= half(0.0h) ? half(1.0h) : half(-1.0h),
                 coordinate.y >= half(0.0h) ? half(1.0h) : half(-1.0h));
}

// Encodes any 3D unit vector in DeRivean's +Y-up planetary coordinate convention onto [-1, 1]^2 (Cigolle et al. 2014).
// Zero-length, NaN, and Inf inputs map deterministically to (0, 0) -> radial up (0, 1, 0) with zero NaN.
float2 encodeOctahedralNormalSigned(float3 unitNormal) {
    const float componentAbsoluteSum = abs(unitNormal.x) + abs(unitNormal.y) + abs(unitNormal.z);
    if (!(componentAbsoluteSum > 1.0e-7) || !isfinite(componentAbsoluteSum)) {
        return float2(0.0, 0.0);
    }
    const float3 projected = unitNormal / componentAbsoluteSum;
    float2 octahedralCoordinate = projected.xz;
    if (projected.y < 0.0) {
        octahedralCoordinate = (1.0 - abs(octahedralCoordinate.yx)) * evaluateOctahedralSignNotZero(octahedralCoordinate);
    }
    return clamp(octahedralCoordinate, float2(-1.0, -1.0), float2(1.0, 1.0));
}

// Decodes a signed [-1, 1]^2 octahedral coordinate back to a finite 3D unit normal (exact on all poles including
// (0, +1, 0), (0, -1, 0), and (0, 0, -1); zero NaN).
float3 decodeOctahedralNormalSigned(float2 octahedralCoordinate) {
    const float2 clampedCoordinate = clamp(octahedralCoordinate, float2(-1.0, -1.0), float2(1.0, 1.0));
    float3 normal = float3(
        clampedCoordinate.x,
        1.0 - abs(clampedCoordinate.x) - abs(clampedCoordinate.y),
        clampedCoordinate.y);
    if (normal.y < 0.0) {
        const float2 folded = (1.0 - abs(normal.zx)) * evaluateOctahedralSignNotZero(normal.xz);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    const float lengthSquared = dot(normal, normal);
    return lengthSquared > 1.0e-12 ? (normal * rsqrt(lengthSquared)) : float3(0.0, 1.0, 0.0);
}

// Packs a 3D unit normal into 32 bits (snorm16x2 octahedral; -66.7% vs 96-bit float3, < 0.004 deg max angular error).
uint packOctahedralNormalSnorm16x2(float3 unitNormal) {
    const float2 octahedralCoordinate = encodeOctahedralNormalSigned(unitNormal);
    const int2 quantized = int2(round(octahedralCoordinate * 32767.0));
    return (uint(quantized.x) & 0xFFFFu) | ((uint(quantized.y) & 0xFFFFu) << 16u);
}

// Unpacks a 32-bit snorm16x2 octahedral normal to a float3 unit vector (zero NaN across all 2^32 input bit patterns).
float3 unpackOctahedralNormalSnorm16x2(uint packedNormalWord) {
    const int signedX = (int(packedNormalWord << 16u)) >> 16;
    const int signedY = (int(packedNormalWord)) >> 16;
    const float2 octahedralCoordinate = float2(float(signedX), float(signedY)) * (1.0 / 32767.0);
    return decodeOctahedralNormalSigned(octahedralCoordinate);
}

// Unpacks a 32-bit snorm16x2 octahedral normal directly into half3 for fp16 BRDF and lighting wave math.
half3 unpackOctahedralNormalSnorm16x2Half(uint packedNormalWord) {
    return half3(unpackOctahedralNormalSnorm16x2(packedNormalWord));
}

// Encodes a 3D unit normal to [0, 1]^2 for 8-bit/channel UNORM textures (e.g., RGBA8_UNORM bent-normal buffers).
float2 encodeOctahedralNormalUnorm8x2(float3 unitNormal) {
    return saturate(encodeOctahedralNormalSigned(unitNormal) * 0.5 + 0.5);
}

// Decodes a [0, 1]^2 UNORM octahedral normal back to a float3 unit vector.
float3 decodeOctahedralNormalUnorm8x2(float2 encodedNormalizedCoordinate) {
    return decodeOctahedralNormalSigned(encodedNormalizedCoordinate * 2.0 - 1.0);
}

// Decodes a [0, 1]^2 UNORM octahedral normal in fp16 wave math for bent-normal ambient shading.
half3 decodeOctahedralNormalUnorm8x2Half(half2 encodedNormalizedCoordinate) {
    const half2 clampedCoordinate =
        clamp(encodedNormalizedCoordinate * half(2.0h) - half(1.0h), half2(-1.0h, -1.0h), half2(1.0h, 1.0h));
    half3 normal = half3(
        clampedCoordinate.x,
        half(1.0h) - abs(clampedCoordinate.x) - abs(clampedCoordinate.y),
        clampedCoordinate.y);
    if (normal.y < half(0.0h)) {
        const half2 folded = (half(1.0h) - abs(normal.zx)) * evaluateOctahedralSignNotZeroHalf(normal.xz);
        normal.x = folded.x;
        normal.z = folded.y;
    }
    const half lengthSquared = dot(normal, normal);
    return lengthSquared > half(1.0e-4h) ? (normal * rsqrt(lengthSquared)) : half3(0.0h, 1.0h, 0.0h);
}

// Packs a 3D unit normal into 16 bits (snorm8x2 octahedral; -83.3% vs 96-bit float3, < 0.7 deg angular error).
uint packOctahedralNormalSnorm8x2(float3 unitNormal) {
    const float2 octahedralCoordinate = encodeOctahedralNormalSigned(unitNormal);
    const int2 quantized = int2(round(octahedralCoordinate * 127.0));
    return (uint(quantized.x) & 0xFFu) | ((uint(quantized.y) & 0xFFu) << 8u);
}

// Unpacks a 16-bit snorm8x2 octahedral normal to a float3 unit vector.
float3 unpackOctahedralNormalSnorm8x2(uint packedLowSixteenBits) {
    const int signedX = (int(packedLowSixteenBits << 24u)) >> 24;
    const int signedY = (int(packedLowSixteenBits << 16u)) >> 24;
    const float2 octahedralCoordinate = float2(float(signedX), float(signedY)) * (1.0 / 127.0);
    return decodeOctahedralNormalSigned(octahedralCoordinate);
}

// Sanitizes and bounds non-negative linear HDR radiance before narrowing to fp16 (half3) so solar photosphere and
// incandescent molten surfaces can never overflow binary16 (65504) into Inf or NaN.
half3 clampLinearRadianceToSafeHalf3(float3 linearRadiance, float maximumSafeRadiance = maximumSafeHalfFloatRadiance) {
    const float3 finiteRadiance = select(isfinite(linearRadiance), linearRadiance, float3(0.0, 0.0, 0.0));
    const float boundedLimit = min(max(maximumSafeRadiance, 0.0), maximumSafeHalfFloatRadiance);
    return half3(clamp(finiteRadiance, float3(0.0, 0.0, 0.0), float3(boundedLimit, boundedLimit, boundedLimit)));
}

// Native fp16 sanitizer for textures sampled directly as half4 (zero fp32 widening or conversion overhead).
half3 sanitizeHalfRadiance3(half3 halfRadiance, half maximumSafeRadiance = half(maximumSafeHalfFloatRadiance)) {
    const half3 zeroRadiance = half3(0.0h, 0.0h, 0.0h);
    const half3 finiteRadiance = select(isfinite(halfRadiance), halfRadiance, zeroRadiance);
    return clamp(finiteRadiance, zeroRadiance, half3(maximumSafeRadiance, maximumSafeRadiance, maximumSafeRadiance));
}

half clampScalarToSafeHalf(float scalarValue, float minimumValue, float maximumValue) {
    const float finiteValue = isfinite(scalarValue) ? scalarValue : minimumValue;
    const float clampedMinimum = max(minimumValue, -maximumSafeHalfFloatRadiance);
    const float clampedMaximum = min(maximumValue, maximumSafeHalfFloatRadiance);
    return half(clamp(finiteValue, clampedMinimum, clampedMaximum));
}

// Builds an orthonormal chart-tangent basis (east, south) orthogonal to any curved planetary radial outward unit
// vector without polar singularities (falls back cleanly from +X to +Z when |radialUpUnit.x| approaches 1).
void buildSafeChartCurvedTangentBasis(
    float3 radialUpUnit, out float3 eastTangentUnitOut, out float3 southTangentUnitOut
) {
    const float3 rawEastTangent = float3(1.0, 0.0, 0.0) - radialUpUnit * radialUpUnit.x;
    const float rawEastLengthSquared = dot(rawEastTangent, rawEastTangent);
    if (rawEastLengthSquared > 1.0e-6) {
        eastTangentUnitOut = rawEastTangent * rsqrt(rawEastLengthSquared);
    } else {
        const float3 fallbackTangent = float3(0.0, 0.0, 1.0) - radialUpUnit * radialUpUnit.z;
        const float fallbackLengthSquared = dot(fallbackTangent, fallbackTangent);
        eastTangentUnitOut =
            fallbackLengthSquared > 1.0e-6 ? (fallbackTangent * rsqrt(fallbackLengthSquared)) : float3(0.0, 0.0, 1.0);
    }
    southTangentUnitOut = cross(eastTangentUnitOut, radialUpUnit);
}
