#pragma once

#include "column-climate/schema/ActiveOceanMaskSignature.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::simulation::columnClimate {

inline constexpr double stepClimateCacheMeanSeaIceTolerance = 0.015;

// Deterministic FNV-1a 64-bit signature of an already-built binary mask (e.g. sub-boiling surface mask).
[[nodiscard]] inline ActiveOceanMaskSignature computeActiveOceanMaskSignatureFromMask(
    std::span<const std::uint8_t> binaryMask) noexcept {
    constexpr std::uint64_t offsetBasis = 14695981039346656037ULL;
    constexpr std::uint64_t prime = 1099511628211ULL;
    std::uint64_t hash = offsetBasis;
    std::uint32_t activeCount = 0U;
    for (const std::uint8_t flag : binaryMask) {
        const std::uint8_t bit = flag != 0U ? 1U : 0U;
        activeCount += bit;
        hash ^= static_cast<std::uint64_t>(bit);
        hash *= prime;
    }
    return ActiveOceanMaskSignature{.activeCellCount = activeCount, .maskHash = hash};
}

[[nodiscard]] inline bool isOceanSeaIceStateWithinTolerance(const ActiveOceanMaskSignature& currentSignature,
                                                            const ActiveOceanMaskSignature& cachedSignature) noexcept {
    if ((currentSignature.openOceanCellCount == 0U) != (cachedSignature.openOceanCellCount == 0U)) {
        return false;
    }
    const std::uint32_t openDelta = (currentSignature.openOceanCellCount > cachedSignature.openOceanCellCount)
                                        ? (currentSignature.openOceanCellCount - cachedSignature.openOceanCellCount)
                                        : (cachedSignature.openOceanCellCount - currentSignature.openOceanCellCount);
    const std::uint32_t activeReference = std::max<std::uint32_t>(currentSignature.activeCellCount, 1U);
    return (static_cast<std::size_t>(openDelta) * 100U <= activeReference) &&
           (std::abs(currentSignature.meanActiveOceanIceFraction - cachedSignature.meanActiveOceanIceFraction) <
            stepClimateCacheMeanSeaIceTolerance);
}

[[nodiscard]] inline bool isOceanExtentWithinTolerance(const ActiveOceanMaskSignature& currentSignature,
                                                       const ActiveOceanMaskSignature& cachedSignature,
                                                       std::uint32_t cellCount) noexcept {
    if ((currentSignature.activeCellCount == 0U) != (cachedSignature.activeCellCount == 0U)) {
        return false;
    }
    const std::uint32_t activeDelta = (currentSignature.activeCellCount > cachedSignature.activeCellCount)
                                          ? (currentSignature.activeCellCount - cachedSignature.activeCellCount)
                                          : (cachedSignature.activeCellCount - currentSignature.activeCellCount);
    return (static_cast<std::size_t>(activeDelta) * 50U <= cellCount) &&
           isOceanSeaIceStateWithinTolerance(currentSignature, cachedSignature);
}

} // namespace derivean::simulation::columnClimate
