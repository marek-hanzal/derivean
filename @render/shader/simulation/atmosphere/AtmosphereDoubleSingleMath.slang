#pragma once

#include "simulation/DoubleSingleCommon.slang"
#include "simulation/atmosphere/AtmosphereEnergyAccounting.slang"

// Exact 48-bit natural logarithm of 2: ln(2) = 0.693147180559945309417...
static const float kNaturalLogarithmTwoHigh = 0.693147182464599609375;
static const float kNaturalLogarithmTwoLow = -1.904654299957768e-9;
static const float kInverseNaturalLogarithmTwo = 1.4426950408889634;

// Fast-math-safe 48-bit double-single addition (Dekker 1971; Priest 1991).
float2 addDoubleSinglePairGpu(float2 firstValue, float2 secondValue) {
    float sumHigh = firstValue.x;
    float sumLow = firstValue.y;
    addDoubleSingleFastMathSafe(sumHigh, sumLow, secondValue.x);
    if (secondValue.y != 0.0) {
        addDoubleSingleFastMathSafe(sumHigh, sumLow, secondValue.y);
    }
    return float2(sumHigh, sumLow);
}

float2 subtractDoubleSinglePairGpu(float2 firstValue, float2 secondValue) {
    return addDoubleSinglePairGpu(firstValue, float2(-secondValue.x, -secondValue.y));
}

// Fast-math-safe 48-bit double-single multiplication using 12x12-bit Dekker splitting.
float2 multiplyDoubleSinglePairGpu(float2 firstValue, float2 secondValue) {
    float productHigh = 0.0;
    float productLow = 0.0;
    multiplyTwoFloatsExactGpu(firstValue.x, secondValue.x, productHigh, productLow);
    const float crossTerms = firstValue.x * secondValue.y + firstValue.y * secondValue.x;
    if (crossTerms != 0.0) {
        addDoubleSingleFastMathSafe(productHigh, productLow, crossTerms);
    }
    return float2(productHigh, productLow);
}

// Fast-math-safe 48-bit double-single three-term residual-refined division
// (Hida, Li, & Bailey 2001; Joldes, Muller, & Popescu 2017).
float2 divideDoubleSinglePairGpu(float2 numerator, float2 denominator) {
    if (denominator.x == 0.0 && denominator.y == 0.0) {
        return float2(0.0, 0.0);
    }
    const float leadingQuotient = numerator.x / denominator.x;
    const float2 firstProduct = multiplyDoubleSinglePairGpu(float2(leadingQuotient, 0.0), denominator);
    const float2 firstResidual = subtractDoubleSinglePairGpu(numerator, firstProduct);
    const float secondQuotient = (firstResidual.x + firstResidual.y) / denominator.x;

    float2 refinedQuotient = splitDoubleSingleSum(leadingQuotient, secondQuotient);
    const float2 secondProduct = multiplyDoubleSinglePairGpu(refinedQuotient, denominator);
    const float2 secondResidual = subtractDoubleSinglePairGpu(numerator, secondProduct);
    const float thirdQuotient = (secondResidual.x + secondResidual.y) / denominator.x;
    addDoubleSingleFastMathSafe(refinedQuotient.x, refinedQuotient.y, thirdQuotient);
    return refinedQuotient;
}

float2 scaleDoubleSingleByPowerOfTwoGpu(float2 value, int binaryExponent) {
    return float2(ldexp(value.x, binaryExponent), ldexp(value.y, binaryExponent));
}

// 48-bit double-single exponential via Cody-Waite range reduction, quartered degree-8 Horner series
// (|r/4| <= 0.0867 -> truncation error < 8e-16), two exact squarings, and exact ldexp scaling.
float2 exponentialDoubleSingleGpu(float2 argument) {
    const float approximateArgument = argument.x + argument.y;
    if (approximateArgument < -80.0) {
        return float2(0.0, 0.0);
    }
    if (approximateArgument > 80.0) {
        return float2(exp(80.0), 0.0);
    }
    const int integerMultiple = int(round(approximateArgument * kInverseNaturalLogarithmTwo));
    const float2 multipleDoubleSingle = float2(float(integerMultiple), 0.0);
    const float2 reducedArgument = subtractDoubleSinglePairGpu(
        argument,
        multiplyDoubleSinglePairGpu(
            multipleDoubleSingle,
            float2(kNaturalLogarithmTwoHigh, kNaturalLogarithmTwoLow)
        )
    );
    const float2 quarteredArgument = scaleDoubleSingleByPowerOfTwoGpu(reducedArgument, -2);

    float2 polynomial = float2(2.4801587642286904e-5, -3.4069960936668198e-13);
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(0.00019841270113829523, -2.7255968749334558e-12));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(0.0013888889225199819, -3.3631094437103215e-11));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(0.0083333337679505348, -4.3461720333759502e-10));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(0.041666667908430099, -1.2417634698280722e-9));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(0.1666666716337204, -4.9670538793122887e-9));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(0.5, 0.0));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(1.0, 0.0));
    polynomial = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(polynomial, quarteredArgument), float2(1.0, 0.0));

    const float2 squared = multiplyDoubleSinglePairGpu(polynomial, polynomial);
    const float2 reconstructed = multiplyDoubleSinglePairGpu(squared, squared);
    return scaleDoubleSingleByPowerOfTwoGpu(reconstructed, integerMultiple);
}

// 48-bit double-single natural logarithm for strictly positive arguments via IEEE-754 exponent
// extraction and atanh-transform series u = (m - 1) / (m + 1) with |u| <= 0.1716.
float2 naturalLogarithmDoubleSingleGpu(float2 value) {
    if (value.x + value.y <= 0.0) {
        return float2(0.0, 0.0);
    }
    int unbiasedExponent = int((asuint(value.x) >> 23u) & 0xFFu) - 127;
    float2 normalized = scaleDoubleSingleByPowerOfTwoGpu(value, -unbiasedExponent);
    if (normalized.x > 1.41421356) {
        unbiasedExponent += 1;
        normalized = scaleDoubleSingleByPowerOfTwoGpu(normalized, -1);
    }

    const float2 ratio = divideDoubleSinglePairGpu(
        subtractDoubleSinglePairGpu(normalized, float2(1.0, 0.0)),
        addDoubleSinglePairGpu(normalized, float2(1.0, 0.0))
    );
    const float2 ratioSquared = multiplyDoubleSinglePairGpu(ratio, ratio);

    // Exact 48-bit double-single reciprocals 1 / (2*k + 1) for odd denominators up to 17.
    float2 series = float2(1.0 / 17.0, 0.0);
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(1.0 / 15.0, 0.0));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(1.0 / 13.0, 0.0));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(0.090909093618392944, -2.7093021159885211e-9));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(0.1111111119389534, -8.2784229471499771e-10));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(0.1428571492433548, -6.3862120036617398e-9));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(0.20000000298023224, -2.9802322831784522e-9));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(0.3333333432674408, -9.9341077586245774e-9));
    series = addDoubleSinglePairGpu(multiplyDoubleSinglePairGpu(series, ratioSquared), float2(1.0, 0.0));

    const float2 logNormalized = scaleDoubleSingleByPowerOfTwoGpu(
        multiplyDoubleSinglePairGpu(ratio, series),
        1
    );
    const float2 exponentContribution = multiplyDoubleSinglePairGpu(
        float2(float(unbiasedExponent), 0.0),
        float2(kNaturalLogarithmTwoHigh, kNaturalLogarithmTwoLow)
    );
    return addDoubleSinglePairGpu(exponentContribution, logNormalized);
}
