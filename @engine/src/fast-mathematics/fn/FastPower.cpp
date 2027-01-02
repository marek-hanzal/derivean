#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/fn/FastPower.hpp"

#include <hwy/highway.h>

#include <cstddef>

namespace derivean::engine::fastMathematics {
namespace {

template <class LaneType, class LoadVectorExponent, class LoadScalarExponent>
void evaluateFastPowerBatchTemplate(const LaneType* bases, LaneType* outputs, std::size_t count,
                                    LoadVectorExponent&& loadVectorExponent,
                                    LoadScalarExponent&& loadScalarExponent) noexcept {
    if (count == 0U || bases == nullptr || outputs == nullptr) {
        return;
    }
    namespace highway = hwy::HWY_NAMESPACE;
    const highway::ScalableTag<LaneType> vectorTag;
    const std::size_t laneCount = highway::Lanes(vectorTag);
    std::size_t elementIndex = 0U;
    for (; elementIndex + laneCount <= count; elementIndex += laneCount) {
        const auto baseVector = highway::LoadU(vectorTag, bases + elementIndex);
        const auto exponentVector = loadVectorExponent(vectorTag, elementIndex);
        if (highway::AllTrue(vectorTag, detail::isFastPowerMask(vectorTag, baseVector, exponentVector))) [[likely]] {
            highway::StoreU(detail::evaluateFastPowerCoreVector(vectorTag, baseVector, exponentVector), vectorTag,
                            outputs + elementIndex);
        } else {
            highway::StoreU(detail::evaluateFastPowerFallbackVector(vectorTag, baseVector, exponentVector), vectorTag,
                            outputs + elementIndex);
        }
    }
    if (elementIndex < count) {
        const highway::FixedTag<LaneType, 1U> scalarTag;
        for (; elementIndex < count; ++elementIndex) {
            outputs[elementIndex] = highway::GetLane(evaluateFastPowerVector(
                scalarTag, highway::Set(scalarTag, bases[elementIndex]), loadScalarExponent(scalarTag, elementIndex)));
        }
    }
}

template <class LaneType>
void evaluateFastPowerArrayBatch(const LaneType* bases, const LaneType* exponents, LaneType* outputs,
                                 std::size_t count) noexcept {
    if (exponents == nullptr) {
        return;
    }
    evaluateFastPowerBatchTemplate(
        bases, outputs, count,
        [exponents](auto tag, std::size_t index) noexcept {
            return hwy::HWY_NAMESPACE::LoadU(tag, exponents + index);
        },
        [exponents](auto tag, std::size_t index) noexcept {
            return hwy::HWY_NAMESPACE::Set(tag, exponents[index]);
        });
}

template <class LaneType>
void evaluateFastPowerConstantBatch(const LaneType* bases, LaneType exponent, LaneType* outputs,
                                    std::size_t count) noexcept {
    evaluateFastPowerBatchTemplate(
        bases, outputs, count,
        [exponent](auto tag, std::size_t) noexcept {
            return hwy::HWY_NAMESPACE::Set(tag, exponent);
        },
        [exponent](auto tag, std::size_t) noexcept {
            return hwy::HWY_NAMESPACE::Set(tag, exponent);
        });
}

} // namespace

void evaluateFastPowerBatch(const float* bases, const float* exponents, float* outputs, std::size_t count) noexcept {
    evaluateFastPowerArrayBatch(bases, exponents, outputs, count);
}

void evaluateFastPowerBatch(const double* bases, const double* exponents, double* outputs, std::size_t count) noexcept {
    evaluateFastPowerArrayBatch(bases, exponents, outputs, count);
}

void evaluateFastPowerScalarExponentBatch(const float* bases, float exponent, float* outputs,
                                          std::size_t count) noexcept {
    evaluateFastPowerConstantBatch(bases, exponent, outputs, count);
}

void evaluateFastPowerScalarExponentBatch(const double* bases, double exponent, double* outputs,
                                          std::size_t count) noexcept {
    evaluateFastPowerConstantBatch(bases, exponent, outputs, count);
}

} // namespace derivean::engine::fastMathematics
