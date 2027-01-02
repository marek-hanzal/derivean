#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/fn/FastExponential.hpp"

#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

namespace derivean::engine::fastMathematics {
namespace {

template <class LaneType>
void evaluateFastExponentialBatchTemplate(const LaneType* exponents, LaneType* outputs, std::size_t count) noexcept {
    detail::evaluateUnaryBatchFastPathBitExact(
        exponents, outputs, count,
        [](auto tag, auto vector) noexcept {
            return detail::isFastExponentialMask(tag, vector);
        },
        [](auto tag, auto vector) noexcept {
            return detail::evaluateFastExponentialCoreVector(tag, vector);
        },
        [](auto tag, auto vector) noexcept {
            return detail::evaluateFastExponentialFallbackVector(tag, vector);
        });
}

} // namespace

void evaluateFastExponentialBatch(const float* exponents, float* outputs, std::size_t count) noexcept {
    evaluateFastExponentialBatchTemplate(exponents, outputs, count);
}

void evaluateFastExponentialBatch(const double* exponents, double* outputs, std::size_t count) noexcept {
    evaluateFastExponentialBatchTemplate(exponents, outputs, count);
}

} // namespace derivean::engine::fastMathematics
