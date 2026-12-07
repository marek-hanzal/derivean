#pragma once

#include "astronomy/type/DoubleDoubleValue.hpp"

#include <cmath>
#include <numbers>

namespace derivean::simulation::astronomy {

// Exact IEEE 754 double-word representation of 2*pi (106-bit significand, error < 8e-32 rad).
inline constexpr DoubleDoubleValue kTwoPiDoubleDouble{
    0x1.921fb54442d18p+2,  // 6.28318530717958623199592693708837032318115234375
    0x1.1a62633145c07p-52, // 2.44929359829470641391882441715064592121015016419e-16
};

inline constexpr DoubleDoubleValue makeDoubleDouble(double scalarValue) noexcept {
    return DoubleDoubleValue{scalarValue, 0.0};
}

inline constexpr double toDoubleValue(const DoubleDoubleValue& value) noexcept {
    return value.highPart + value.lowPart;
}

inline constexpr DoubleDoubleValue negateDoubleDouble(const DoubleDoubleValue& value) noexcept {
    return DoubleDoubleValue{-value.highPart, -value.lowPart};
}

// Total order on normalized non-overlapping double-word values (-1 if left < right, 0 if equal, +1 if left > right).
inline constexpr int compareDoubleDouble(
    const DoubleDoubleValue& leftValue,
    const DoubleDoubleValue& rightValue
) noexcept {
    if (leftValue.highPart < rightValue.highPart) {
        return -1;
    }
    if (leftValue.highPart > rightValue.highPart) {
        return 1;
    }
    if (leftValue.lowPart < rightValue.lowPart) {
        return -1;
    }
    if (leftValue.lowPart > rightValue.lowPart) {
        return 1;
    }
    return 0;
}

inline constexpr DoubleDoubleValue maxDoubleDouble(
    const DoubleDoubleValue& leftValue,
    const DoubleDoubleValue& rightValue
) noexcept {
    return (compareDoubleDouble(leftValue, rightValue) >= 0) ? leftValue : rightValue;
}

inline constexpr DoubleDoubleValue minDoubleDouble(
    const DoubleDoubleValue& leftValue,
    const DoubleDoubleValue& rightValue
) noexcept {
    return (compareDoubleDouble(leftValue, rightValue) <= 0) ? leftValue : rightValue;
}

inline constexpr DoubleDoubleValue clampDoubleDouble(
    const DoubleDoubleValue& value,
    const DoubleDoubleValue& minimumValue,
    const DoubleDoubleValue& maximumValue
) noexcept {
    return minDoubleDouble(maxDoubleDouble(value, minimumValue), maximumValue);
}

// Error-free sum (Knuth 1997, TAOCP Vol. 2, §4.2.2, Theorem B: TwoSum) returning a normalized
// non-overlapping pair where highPart + lowPart == firstValue + secondValue exactly in real arithmetic.
inline DoubleDoubleValue makeDoubleDoubleFromSum(double firstValue, double secondValue) noexcept {
    const double roundedSum = firstValue + secondValue;
    const double virtualSecondValue = roundedSum - firstValue;
    const double roundingResidual =
        (firstValue - (roundedSum - virtualSecondValue)) + (secondValue - virtualSecondValue);
    return DoubleDoubleValue{roundedSum, roundingResidual};
}

// Error-free product via hardware-exact IEEE 754 FMA (Dekker 1971; Joldes, Muller & Popescu 2017, TwoProd).
inline DoubleDoubleValue makeDoubleDoubleFromProduct(double firstValue, double secondValue) noexcept {
    const double roundedProduct = firstValue * secondValue;
    const double roundingResidual = std::fma(firstValue, secondValue, -roundedProduct);
    return DoubleDoubleValue{roundedProduct, roundingResidual};
}

// Accurate double-word addition (Joldes, Muller & Popescu 2017, Algorithm 6: AccurateDWPlusDW),
// using unconditional TwoSum renormalization steps so no operand magnitude precondition can ever be violated.
inline DoubleDoubleValue addDoubleDouble(
    const DoubleDoubleValue& leftValue,
    const DoubleDoubleValue& rightValue
) noexcept {
    const DoubleDoubleValue highSum = makeDoubleDoubleFromSum(leftValue.highPart, rightValue.highPart);
    const DoubleDoubleValue lowSum = makeDoubleDoubleFromSum(leftValue.lowPart, rightValue.lowPart);
    const DoubleDoubleValue combinedHigh =
        makeDoubleDoubleFromSum(highSum.highPart, highSum.lowPart + lowSum.highPart);
    return makeDoubleDoubleFromSum(combinedHigh.highPart, combinedHigh.lowPart + lowSum.lowPart);
}

inline DoubleDoubleValue subtractDoubleDouble(
    const DoubleDoubleValue& leftValue,
    const DoubleDoubleValue& rightValue
) noexcept {
    return addDoubleDouble(leftValue, negateDoubleDouble(rightValue));
}

// Accurate FMA double-word multiplication (Joldes, Muller & Popescu 2017, Algorithm 12: DWTimesDW).
inline DoubleDoubleValue multiplyDoubleDouble(
    const DoubleDoubleValue& leftValue,
    const DoubleDoubleValue& rightValue
) noexcept {
    const DoubleDoubleValue highProduct = makeDoubleDoubleFromProduct(leftValue.highPart, rightValue.highPart);
    const double crossTerms = std::fma(leftValue.highPart, rightValue.lowPart, leftValue.lowPart * rightValue.highPart);
    return makeDoubleDoubleFromSum(highProduct.highPart, highProduct.lowPart + crossTerms);
}

// Accurate three-term double-word division preserving full 106-bit significand precision.
inline DoubleDoubleValue divideDoubleDouble(
    const DoubleDoubleValue& numerator,
    const DoubleDoubleValue& denominator
) noexcept {
    const double quotientHigh = numerator.highPart / denominator.highPart;
    const DoubleDoubleValue firstResidual =
        subtractDoubleDouble(numerator, multiplyDoubleDouble(denominator, makeDoubleDouble(quotientHigh)));
    const double quotientMiddle = firstResidual.highPart / denominator.highPart;
    const DoubleDoubleValue secondResidual =
        subtractDoubleDouble(firstResidual, multiplyDoubleDouble(denominator, makeDoubleDouble(quotientMiddle)));
    const double quotientLow = secondResidual.highPart / denominator.highPart;
    const DoubleDoubleValue leadingQuotient = makeDoubleDoubleFromSum(quotientHigh, quotientMiddle);
    return addDoubleDouble(leadingQuotient, makeDoubleDouble(quotientLow));
}

// 106-bit square root via binary64 std::sqrt followed by one exact double-word Newton-Raphson refinement.
inline DoubleDoubleValue computeSquareRootDoubleDouble(const DoubleDoubleValue& value) noexcept {
    if (value.highPart <= 0.0) {
        return DoubleDoubleValue{0.0, 0.0};
    }
    const double rootHigh = std::sqrt(value.highPart);
    const DoubleDoubleValue rootSquared = makeDoubleDoubleFromProduct(rootHigh, rootHigh);
    const DoubleDoubleValue residual = subtractDoubleDouble(value, rootSquared);
    const double rootLow = toDoubleValue(residual) / (2.0 * rootHigh);
    return makeDoubleDoubleFromSum(rootHigh, rootLow);
}

// Exact binary-exponentiation evaluation of baseValue^13 in double-word arithmetic (5 multiplications).
inline DoubleDoubleValue computeIntegerPowerThirteenDoubleDouble(const DoubleDoubleValue& baseValue) noexcept {
    const DoubleDoubleValue powerTwo = multiplyDoubleDouble(baseValue, baseValue);
    const DoubleDoubleValue powerFour = multiplyDoubleDouble(powerTwo, powerTwo);
    const DoubleDoubleValue powerEight = multiplyDoubleDouble(powerFour, powerFour);
    return multiplyDoubleDouble(multiplyDoubleDouble(powerEight, powerFour), baseValue);
}

// 106-bit principal 13th root u^(1/13) for positive radicand via two Newton-Raphson iterations on r^13 - u = 0.
inline DoubleDoubleValue computeThirteenthRootDoubleDouble(const DoubleDoubleValue& radicand) noexcept {
    if (radicand.highPart <= 0.0) {
        return DoubleDoubleValue{0.0, 0.0};
    }
    DoubleDoubleValue root = makeDoubleDouble(std::exp(std::log(radicand.highPart) / 13.0));
    const DoubleDoubleValue thirteen = makeDoubleDouble(13.0);
    for (int iterationIndex = 0; iterationIndex < 2; ++iterationIndex) {
        const DoubleDoubleValue rootPowerTwo = multiplyDoubleDouble(root, root);
        const DoubleDoubleValue rootPowerFour = multiplyDoubleDouble(rootPowerTwo, rootPowerTwo);
        const DoubleDoubleValue rootPowerEight = multiplyDoubleDouble(rootPowerFour, rootPowerFour);
        const DoubleDoubleValue rootPowerTwelve = multiplyDoubleDouble(rootPowerEight, rootPowerFour);
        const DoubleDoubleValue rootPowerThirteen = multiplyDoubleDouble(rootPowerTwelve, root);
        const DoubleDoubleValue residual = subtractDoubleDouble(radicand, rootPowerThirteen);
        const DoubleDoubleValue derivative = multiplyDoubleDouble(thirteen, rootPowerTwelve);
        root = addDoubleDouble(root, divideDoubleDouble(residual, derivative));
    }
    return root;
}

// Cancellation-free 106-bit evaluation of 1 - u^(1/13) = (1 - u) / (1 + r + r^2 + ... + r^12) for r = u^(1/13) > 0.
inline DoubleDoubleValue computeOneMinusThirteenthRootDoubleDouble(
    const DoubleDoubleValue& radicand,
    const DoubleDoubleValue& thirteenthRoot
) noexcept {
    const DoubleDoubleValue one = makeDoubleDouble(1.0);
    const DoubleDoubleValue oneMinusRadicand = subtractDoubleDouble(one, radicand);
    DoubleDoubleValue geometricSum = one;
    for (int termIndex = 0; termIndex < 12; ++termIndex) {
        geometricSum = addDoubleDouble(one, multiplyDoubleDouble(geometricSum, thirteenthRoot));
    }
    return divideDoubleDouble(oneMinusRadicand, geometricSum);
}

// Reduces an arbitrary double-word revolution count modulo 1 into (-pi, pi] radians with full 106-bit accuracy.
inline DoubleDoubleValue wrapRevolutionsToMinusPiPiDoubleDouble(const DoubleDoubleValue& revolutions) noexcept {
    if (!std::isfinite(revolutions.highPart) || !std::isfinite(revolutions.lowPart)) {
        return DoubleDoubleValue{0.0, 0.0};
    }
    const double integerRevolutionsHigh = std::round(revolutions.highPart);
    DoubleDoubleValue fractionalRevolutions = subtractDoubleDouble(revolutions, makeDoubleDouble(integerRevolutionsHigh));
    const double integerRevolutionsResidual = std::round(fractionalRevolutions.highPart);
    if (integerRevolutionsResidual != 0.0) {
        fractionalRevolutions =
            subtractDoubleDouble(fractionalRevolutions, makeDoubleDouble(integerRevolutionsResidual));
    }
    return multiplyDoubleDouble(fractionalRevolutions, kTwoPiDoubleDouble);
}

// Reduces an arbitrary double-word angle [rad] modulo 2*pi into (-pi, pi] preserving ~100+ bits of phase precision.
inline DoubleDoubleValue wrapAngleToMinusPiPiDoubleDouble(const DoubleDoubleValue& angleRadians) noexcept {
    if (!std::isfinite(angleRadians.highPart) || !std::isfinite(angleRadians.lowPart)) {
        return DoubleDoubleValue{0.0, 0.0};
    }
    const DoubleDoubleValue revolutions = divideDoubleDouble(angleRadians, kTwoPiDoubleDouble);
    const double integerRevolutionsHigh = std::round(revolutions.highPart);
    DoubleDoubleValue remainder = subtractDoubleDouble(
        angleRadians,
        multiplyDoubleDouble(makeDoubleDouble(integerRevolutionsHigh), kTwoPiDoubleDouble)
    );
    const double integerRevolutionsResidual = std::round(remainder.highPart / kTwoPiDoubleDouble.highPart);
    if (integerRevolutionsResidual != 0.0) {
        remainder = subtractDoubleDouble(
            remainder,
            multiplyDoubleDouble(makeDoubleDouble(integerRevolutionsResidual), kTwoPiDoubleDouble)
        );
    }
    return remainder;
}

inline double convertWrappedAngleToMinusPiPiDouble(const DoubleDoubleValue& wrappedAngleRadians) noexcept {
    constexpr double kTwoPi = 2.0 * std::numbers::pi;
    double wrapped = toDoubleValue(wrappedAngleRadians);
    if (!std::isfinite(wrapped)) {
        return 0.0;
    }
    if (wrapped <= -std::numbers::pi) {
        wrapped += kTwoPi;
    } else if (wrapped > std::numbers::pi) {
        wrapped -= kTwoPi;
    }
    return wrapped;
}

} // namespace derivean::simulation::astronomy
