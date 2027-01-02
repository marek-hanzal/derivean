// Portable Google Highway SIMD batch transcendentals (Exp, Expm1, Simon-Glatzel, Erf) for thermodynamics and rheology.
// See docs/credits.md (Google Highway; Clenshaw 1955; Mason & Handscomb 2003).
#pragma once

#include "thermodynamics/fn/ChebyshevElementaryFunctions.hpp"
#include "thermodynamics/schema/SimonGlatzelCurve.hpp"

#include <hwy/contrib/math/math-inl.h>
#include <hwy/highway.h>

#include <cmath>
#include <cstddef>

namespace derivean::simulation::thermodynamics {

// Evaluates outputs[i] = exp(inputs[i]) using Google Highway SIMD (1 ULP accuracy over [-DBL_MAX, 706]).
inline void evaluateExponentialBatchHighway(const double* inputs, double* outputs, std::size_t count) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto argument = highway::LoadU(doubleTag, inputs + index);
        highway::StoreU(highway::Exp(doubleTag, argument), doubleTag, outputs + index);
    }
    if (index < count) {
        const std::size_t remainingCount = count - index;
        const auto argument = highway::LoadN(doubleTag, inputs + index, remainingCount);
        highway::StoreN(highway::Exp(doubleTag, argument), doubleTag, outputs + index, remainingCount);
    }
}

// Evaluates outputs[i] = -expm1(-positiveArguments[i]) = 1 - exp(-positiveArguments[i]) using Google Highway SIMD.
inline void evaluateOneMinusNegativeExpBatchHighway(const double* positiveArguments, double* outputs,
                                                    std::size_t count) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto argument = highway::LoadU(doubleTag, positiveArguments + index);
        const auto value = highway::Neg(highway::Expm1(doubleTag, highway::Neg(argument)));
        highway::StoreU(value, doubleTag, outputs + index);
    }
    if (index < count) {
        const std::size_t remainingCount = count - index;
        const auto argument = highway::LoadN(doubleTag, positiveArguments + index, remainingCount);
        const auto value = highway::Neg(highway::Expm1(doubleTag, highway::Neg(argument)));
        highway::StoreN(value, doubleTag, outputs + index, remainingCount);
    }
}

// Evaluates Simon-Glatzel melting temperatures T_ref * exp(exponent * log1p(P / P_scale)) in Highway SIMD batches.
// Uses identical Highway SIMD lanes for both full vectors and partial tails (LoadN/StoreN) so chunk boundaries never
// introduce 1-2 ULP slice differences.
inline void evaluateSimonGlatzelBatchHighway(const SimonGlatzelCurve& curve, const double* pressuresPascals,
                                             double* temperaturesKelvinOut, std::size_t count) noexcept {
    if (!(curve.pressureScalePascals > 0.0) || !(curve.exponent > 0.0)) {
        for (std::size_t index = 0U; index < count; ++index) {
            temperaturesKelvinOut[index] = curve.referenceTemperatureKelvin;
        }
        return;
    }
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const double inversePressureScale = 1.0 / curve.pressureScalePascals;
    const auto zeroVector = highway::Zero(doubleTag);
    const auto inverseScaleVector = highway::Set(doubleTag, inversePressureScale);
    const auto exponentVector = highway::Set(doubleTag, curve.exponent);
    const auto referenceTemperatureVector = highway::Set(doubleTag, curve.referenceTemperatureKelvin);
    const auto evaluateVector = [&](const auto pressureVector) noexcept {
        const auto nonNegativePressure = highway::Max(pressureVector, zeroVector);
        const auto scaledPressure = highway::Mul(nonNegativePressure, inverseScaleVector);
        const auto logPressureFactor = highway::Log1p(doubleTag, scaledPressure);
        return highway::Mul(referenceTemperatureVector,
                            highway::Exp(doubleTag, highway::Mul(exponentVector, logPressureFactor)));
    };
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto temperatureVector = evaluateVector(highway::LoadU(doubleTag, pressuresPascals + index));
        highway::StoreU(temperatureVector, doubleTag, temperaturesKelvinOut + index);
    }
    if (index < count) {
        const std::size_t remainingCount = count - index;
        const auto temperatureVector =
            evaluateVector(highway::LoadN(doubleTag, pressuresPascals + index, remainingCount));
        highway::StoreN(temperatureVector, doubleTag, temperaturesKelvinOut + index, remainingCount);
    }
}

// Google Highway SIMD batch evaluation of erf(z) reusing the shared < 1 KB consteval Chebyshev tables.
inline void evaluateChebyshevErrorFunctionBatchHighway(const double* inputs, double* outputs,
                                                       std::size_t count) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    const auto oneVector = highway::Set(doubleTag, 1.0);
    const auto twoVector = highway::Set(doubleTag, 2.0);
    const auto leadingVector = highway::Set(doubleTag, detail::twoOverSquareRootPi);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto argumentVector = highway::LoadU(doubleTag, inputs + index);
        const auto magnitudeVector = highway::Abs(argumentVector);
        if (highway::AllTrue(doubleTag, highway::Le(magnitudeVector, oneVector))) {
            const auto squaredVector = highway::Mul(magnitudeVector, magnitudeVector);
            const auto normalizedVector = highway::MulSub(twoVector, squaredVector, oneVector);
            const auto tailVector = evaluateMonomialEstrinNormalizedHighway<12U>(
                doubleTag, detail::errorFunctionUnitTailChebyshev.coefficients, normalizedVector);
            const auto scaledVector = highway::NegMulAdd(squaredVector, tailVector, leadingVector);
            highway::StoreU(highway::Mul(argumentVector, scaledVector), doubleTag, outputs + index);
        } else {
            for (std::size_t laneIndex = 0U; laneIndex < laneCount; ++laneIndex) {
                outputs[index + laneIndex] = evaluateChebyshevErrorFunction(inputs[index + laneIndex]);
            }
        }
    }
    for (; index < count; ++index) {
        outputs[index] = evaluateChebyshevErrorFunction(inputs[index]);
    }
}

} // namespace derivean::simulation::thermodynamics
