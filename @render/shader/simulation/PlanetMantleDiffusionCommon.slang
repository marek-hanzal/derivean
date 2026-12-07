#pragma once
// Shared 64-bit exact fixed-point (Q23.40: range +/-8.38e6 K, quantum 2^-40 K ~= 9.09e-13 K) arithmetic
// for fast-math-immune, bit-identically conservative GPU Chebyshev mantle diffusion on orthogonal SCVT meshes
// (Droniou 2014; Tal-Ezer & Kosloff 1984; Bergamaschi & Vianello 2000; Dekker 1971).
#include "simulation/RadiativeTransferCommon.slang"

struct PlanetMantleDiffusionStencil {
    uint4 neighborCellIndicesLow;
    uint4 neighborCellIndicesHighAndMetadata;
    float4 normalizedEdgeWeightsLow;
    float4 normalizedEdgeWeightsHighAndRelativeInverseArea;
};

struct PlanetMantleDiffusionState {
    float4 upperAndLowerDoubleSingle;
    float4 broadDoubleSingleAndReserved;
};

int2 unpackFixed64Gpu(float2 packedWords) {
    return int2(asint(packedWords.x), asint(packedWords.y));
}

float2 packFixed64Gpu(int2 fixedValue) {
    return float2(asfloat(fixedValue.x), asfloat(fixedValue.y));
}

int2 addFixed64Gpu(int2 firstValue, int2 secondValue) {
    const uint firstLow = asuint(firstValue.y);
    const uint secondLow = asuint(secondValue.y);
    const uint sumLow = firstLow + secondLow;
    const int carry = (sumLow < firstLow) ? 1 : 0;
    return int2(firstValue.x + secondValue.x + carry, asint(sumLow));
}

int2 subtractFixed64Gpu(int2 firstValue, int2 secondValue) {
    const uint firstLow = asuint(firstValue.y);
    const uint secondLow = asuint(secondValue.y);
    const uint differenceLow = firstLow - secondLow;
    const int borrow = (firstLow < secondLow) ? 1 : 0;
    return int2(firstValue.x - secondValue.x - borrow, asint(differenceLow));
}

int2 doubleFixed64Gpu(int2 value) {
    const uint lowWord = asuint(value.y);
    const int carry = int(lowWord >> 31u);
    return int2((value.x << 1) | carry, asint(lowWord << 1u));
}

int2 negateUnsigned64ToSignedGpu(uint magnitudeHigh, uint magnitudeLow, bool isNegative) {
    if (!isNegative) {
        return int2(int(magnitudeHigh), asint(magnitudeLow));
    }
    const uint negatedLow = 0u - magnitudeLow;
    const uint borrow = (magnitudeLow != 0u) ? 1u : 0u;
    const uint negatedHigh = 0u - magnitudeHigh - borrow;
    return int2(asint(negatedHigh), asint(negatedLow));
}

// Converts an FP32 edge flux to exact signed Q23.40 fixed-point with bit-exact antisymmetric negation.
int2 convertFloatFluxToFixed64Gpu(float fluxValue, bool flipSign) {
    if (fluxValue == 0.0) {
        return int2(0, 0);
    }
    const bool isNegative = (fluxValue < 0.0) != flipSign;
    const float magnitude = abs(fluxValue);
    const float scaledHigh = magnitude * 256.0;
    const uint highWord = uint(floor(scaledHigh));
    const float remainder = max(0.0, scaledHigh - float(highWord));
    const float scaledLow = remainder * 4294967296.0;
    const uint lowWord = (scaledLow >= 4294967295.0) ? 0xFFFFFFFFu : uint(floor(scaledLow));
    return negateUnsigned64ToSignedGpu(highWord, lowWord, isNegative);
}

// Converts signed Q23.40 fixed-point q_k into 48-bit FP32 temperature pair (high, low) scaled by relativeInverseArea.
float2 convertFixed64ToScaledTemperaturePairGpu(int2 fixedValue, float relativeInverseArea) {
    const int topBits = fixedValue.x >> 16;
    const int bottomBits = fixedValue.x - (topBits << 16);
    const float highTemperature =
        (float(topBits) * 256.0 + float(bottomBits) * (1.0 / 256.0)) * relativeInverseArea;
    const float lowTemperature =
        (float(asuint(fixedValue.y)) * (1.0 / 1099511627776.0)) * relativeInverseArea;
    return float2(highTemperature, lowTemperature);
}

void multiplyUnsigned32x32To64Gpu(uint firstFactor, uint secondFactor, out uint productHigh, out uint productLow) {
    const uint firstLow = firstFactor & 0xFFFFu;
    const uint firstHigh = firstFactor >> 16u;
    const uint secondLow = secondFactor & 0xFFFFu;
    const uint secondHigh = secondFactor >> 16u;

    const uint lowLow = firstLow * secondLow;
    const uint lowHigh = firstLow * secondHigh;
    const uint highLow = firstHigh * secondLow;
    const uint highHigh = firstHigh * secondHigh;

    const uint middleLow = (lowLow >> 16u) + (lowHigh & 0xFFFFu) + (highLow & 0xFFFFu);
    productLow = (lowLow & 0xFFFFu) | (middleLow << 16u);
    productHigh = highHigh + (lowHigh >> 16u) + (highLow >> 16u) + (middleLow >> 16u);
}

// Multiplies signed Q23.40 fixed-point value by scalarCoefficient (|scalar| <= 2.0) with unbiased round-to-nearest.
int2 multiplyFixed64ByCoefficientRoundedGpu(int2 fixedValue, float scalarCoefficient) {
    if (scalarCoefficient == 0.0 || (fixedValue.x == 0 && fixedValue.y == 0)) {
        return int2(0, 0);
    }
    const bool isValueNegative = (fixedValue.x < 0);
    const bool isResultNegative = isValueNegative != (scalarCoefficient < 0.0);
    const uint rawLow = asuint(fixedValue.y);
    uint magnitudeLow = rawLow;
    uint magnitudeHigh = uint(fixedValue.x);
    if (isValueNegative) {
        magnitudeLow = 0u - rawLow;
        const uint borrow = (rawLow != 0u) ? 1u : 0u;
        magnitudeHigh = 0u - asuint(fixedValue.x) - borrow;
    }

    const uint scaledCoefficient = uint(round(abs(scalarCoefficient) * 1073741824.0));
    uint lowProductHigh, lowProductLow;
    uint highProductHigh, highProductLow;
    multiplyUnsigned32x32To64Gpu(magnitudeLow, scaledCoefficient, lowProductHigh, lowProductLow);
    multiplyUnsigned32x32To64Gpu(magnitudeHigh, scaledCoefficient, highProductHigh, highProductLow);

    const uint middleWord = lowProductHigh + highProductLow;
    const uint middleCarry = (middleWord < lowProductHigh) ? 1u : 0u;
    const uint topWord = highProductHigh + middleCarry;

    // Add 2^29 rounding bias before right-shifting 96-bit product by 30 bits.
    const uint roundedLow = lowProductLow + 0x20000000u;
    const uint roundCarryLow = (roundedLow < lowProductLow) ? 1u : 0u;
    const uint roundedMiddle = middleWord + roundCarryLow;
    const uint roundCarryMiddle = (roundedMiddle < middleWord) ? 1u : 0u;
    const uint roundedTop = topWord + roundCarryMiddle;

    const uint resultLow = (roundedLow >> 30u) | (roundedMiddle << 2u);
    const uint resultHigh = (roundedMiddle >> 30u) | (roundedTop << 2u);
    return negateUnsigned64ToSignedGpu(resultHigh, resultLow, isResultNegative);
}

float truncateMantissaTwelveBitsGpu(float value) {
    return asfloat(asuint(value) & 0xFFFFF000u);
}

// Final-stage exact conversion: Q23.40 q_accum -> 48-bit double-single temperature increment via Dekker 12-bit splitting.
float2 convertFixed64ToFinalTemperatureIncrementGpu(
    int2 fixedValue,
    float relativeInverseAreaHigh,
    float relativeInverseAreaLow
) {
    if (fixedValue.x == 0 && fixedValue.y == 0) {
        return float2(0.0, 0.0);
    }
    const bool isNegative = (fixedValue.x < 0);
    const uint rawLow = asuint(fixedValue.y);
    uint magnitudeLow = rawLow;
    uint magnitudeHigh = uint(fixedValue.x);
    if (isNegative) {
        magnitudeLow = 0u - rawLow;
        const uint borrow = (rawLow != 0u) ? 1u : 0u;
        magnitudeHigh = 0u - asuint(fixedValue.x) - borrow;
    }

    const float signScale = isNegative ? -1.0 : 1.0;
    const float mostSignificantTerm = signScale * float(magnitudeHigh >> 16u) * 256.0;
    const float upperMiddleTerm = signScale * float(magnitudeHigh & 0xFFFFu) * (1.0 / 256.0);
    const float lowerMiddleTerm = signScale * float(magnitudeLow >> 16u) * (1.0 / 16777216.0);
    const float leastSignificantTerm = signScale * float(magnitudeLow & 0xFFFFu) * (1.0 / 1099511627776.0);

    // Accumulate in strictly descending magnitude order into 48-bit (areaScaledHeatHigh, areaScaledHeatLow).
    float areaScaledHeatHigh = mostSignificantTerm;
    float areaScaledHeatLow = 0.0;
    addDoubleSingleFastMathSafe(areaScaledHeatHigh, areaScaledHeatLow, upperMiddleTerm);
    addDoubleSingleFastMathSafe(areaScaledHeatHigh, areaScaledHeatLow, lowerMiddleTerm);
    addDoubleSingleFastMathSafe(areaScaledHeatHigh, areaScaledHeatLow, leastSignificantTerm);

    // Exact 12-bit Dekker product (areaScaledHeatHigh + areaScaledHeatLow) * (relativeInverseAreaHigh + relativeInverseAreaLow).
    const float heatSplitHigh = truncateMantissaTwelveBitsGpu(areaScaledHeatHigh);
    const float heatSplitLow = areaScaledHeatHigh - heatSplitHigh;
    const float areaSplitHigh = truncateMantissaTwelveBitsGpu(relativeInverseAreaHigh);
    const float areaSplitLow = relativeInverseAreaHigh - areaSplitHigh;

    float resultHigh = heatSplitHigh * areaSplitHigh;
    float resultLow = 0.0;
    addDoubleSingleFastMathSafe(resultHigh, resultLow, heatSplitHigh * areaSplitLow + heatSplitLow * areaSplitHigh);
    addDoubleSingleFastMathSafe(resultHigh, resultLow, heatSplitLow * areaSplitLow);
    addDoubleSingleFastMathSafe(
        resultHigh,
        resultLow,
        areaScaledHeatHigh * relativeInverseAreaLow + areaScaledHeatLow * relativeInverseAreaHigh
    );
    addDoubleSingleFastMathSafe(resultHigh, resultLow, areaScaledHeatLow * relativeInverseAreaLow);
    return float2(resultHigh, resultLow);
}
