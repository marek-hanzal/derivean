#pragma once

#include "spherical-multigrid/schema/TangentBlockMultigridOperator.hpp"

#include <cstdint>
#include <limits>

namespace derivean::simulation::sphericalMultigrid::detail {

inline constexpr std::uint32_t coarseDiagonalSlotSentinel = std::numeric_limits<std::uint32_t>::max();
inline constexpr std::uint32_t parallelCoarsenThreshold = 1024U;

[[nodiscard]] constexpr std::uint32_t computeCoarsenChunkSize(std::uint32_t coarseCellCount) noexcept {
    return (coarseCellCount >= 8192U) ? 1024U : 256U;
}

[[nodiscard]] inline Block2x2 multiplyBlocks(const Block2x2& left, const Block2x2& right) noexcept {
    return {
        left[0] * right[0] + left[1] * right[2],
        left[0] * right[1] + left[1] * right[3],
        left[2] * right[0] + left[3] * right[2],
        left[2] * right[1] + left[3] * right[3],
    };
}

[[nodiscard]] inline Block2x2 multiplyTransposeLeftBlock(const Block2x2& left, const Block2x2& right) noexcept {
    return {
        left[0] * right[0] + left[2] * right[2],
        left[0] * right[1] + left[2] * right[3],
        left[1] * right[0] + left[3] * right[2],
        left[1] * right[1] + left[3] * right[3],
    };
}

inline void accumulateBlock(Block2x2& target, const Block2x2& delta) noexcept {
    target[0] += delta[0];
    target[1] += delta[1];
    target[2] += delta[2];
    target[3] += delta[3];
}

} // namespace derivean::simulation::sphericalMultigrid::detail
