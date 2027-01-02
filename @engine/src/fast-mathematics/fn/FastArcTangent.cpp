#pragma STDC FP_CONTRACT OFF

#include "fast-mathematics/fn/FastArcTangent.hpp"

#include "fast-mathematics/fn/InternalFastMathematicsPrimitives.hpp"

namespace derivean::engine::fastMathematics {
namespace {

template <class LaneType>
void evaluateFastTwoArgumentArcTangentBatchTemplate(const LaneType* coordinatesY, const LaneType* coordinatesX,
                                                    LaneType* outputs, std::size_t count) noexcept {
    detail::evaluateBinaryBatchFastPathBitExact(
        coordinatesY, coordinatesX, outputs, count,
        [](auto tag, auto vectorY, auto vectorX) noexcept {
            return detail::isFastTwoArgumentArcTangentMask(tag, vectorY, vectorX);
        },
        [](auto tag, auto vectorY, auto vectorX) noexcept {
            return detail::evaluateFastTwoArgumentArcTangentCoreVector(tag, vectorY, vectorX);
        },
        [](auto tag, auto vectorY, auto vectorX) noexcept {
            return detail::evaluateFastTwoArgumentArcTangentFallbackVector(tag, vectorY, vectorX);
        });
}

} // namespace

void evaluateFastTwoArgumentArcTangentBatch(const float* coordinatesY, const float* coordinatesX, float* outputs,
                                            std::size_t count) noexcept {
    evaluateFastTwoArgumentArcTangentBatchTemplate(coordinatesY, coordinatesX, outputs, count);
}

void evaluateFastTwoArgumentArcTangentBatch(const double* coordinatesY, const double* coordinatesX, double* outputs,
                                            std::size_t count) noexcept {
    evaluateFastTwoArgumentArcTangentBatchTemplate(coordinatesY, coordinatesX, outputs, count);
}

} // namespace derivean::engine::fastMathematics
