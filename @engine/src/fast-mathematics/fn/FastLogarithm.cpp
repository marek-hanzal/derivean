#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/fn/FastLogarithm.hpp"

#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

namespace derivean::engine::fastMathematics {
namespace {

template <class LaneType>
void evaluateFastNaturalLogarithmBatchTemplate(const LaneType* values, LaneType* outputs, std::size_t count) noexcept {
    detail::evaluateUnaryBatchFastPathBitExact(
        values, outputs, count,
        [](auto tag, auto vector) noexcept {
            return detail::isFastNaturalLogarithmMask(tag, vector);
        },
        [](auto tag, auto vector) noexcept {
            return detail::evaluateFastNaturalLogarithmCoreVector(tag, vector);
        },
        [](auto tag, auto vector) noexcept {
            return detail::evaluateFastNaturalLogarithmFallbackVector(tag, vector);
        });
}

} // namespace

void evaluateFastNaturalLogarithmBatch(const float* values, float* outputs, std::size_t count) noexcept {
    evaluateFastNaturalLogarithmBatchTemplate(values, outputs, count);
}

void evaluateFastNaturalLogarithmBatch(const double* values, double* outputs, std::size_t count) noexcept {
    evaluateFastNaturalLogarithmBatchTemplate(values, outputs, count);
}

} // namespace derivean::engine::fastMathematics
