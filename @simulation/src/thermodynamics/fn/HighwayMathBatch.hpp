// Portable Google Highway SIMD batch transcendentals (Exp, Expm1, Log1p) for thermodynamics and settling.
// See docs/credits.md (Google Highway).
#pragma once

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
    for (; index < count; ++index) {
        outputs[index] = std::exp(inputs[index]);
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
    for (; index < count; ++index) {
        outputs[index] = -std::expm1(-positiveArguments[index]);
    }
}

// Evaluates outputs[i] = log1p(nonNegativeArguments[i]) using Google Highway SIMD (2 ULP accuracy over [0, DBL_MAX]).
inline void evaluateLog1pBatchHighway(const double* nonNegativeArguments, double* outputs, std::size_t count) noexcept {
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<double> doubleTag;
    const std::size_t laneCount = highway::Lanes(doubleTag);
    std::size_t index = 0U;
    for (; index + laneCount <= count; index += laneCount) {
        const auto argument = highway::LoadU(doubleTag, nonNegativeArguments + index);
        highway::StoreU(highway::Log1p(doubleTag, argument), doubleTag, outputs + index);
    }
    for (; index < count; ++index) {
        outputs[index] = std::log1p(nonNegativeArguments[index]);
    }
}

} // namespace derivean::simulation::thermodynamics
