#pragma once

#include "frame-arena/constant/FrameArenaConstants.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::engine::frameArena {

[[nodiscard]] constexpr bool isPowerOfTwoAlignment(std::size_t alignmentBytes) noexcept {
    return alignmentBytes > 0U && (alignmentBytes & (alignmentBytes - 1U)) == 0U;
}

// Overflow-proof alignment and bounds computation for linear bump-pointer allocation (Hanson 1990).
[[nodiscard]] constexpr bool tryComputeAlignedAllocationOffset(std::uintptr_t baseAddress,
                                                               std::size_t currentOffsetBytes,
                                                               std::size_t requestedByteCount,
                                                               std::size_t alignmentBytes, std::size_t capacityBytes,
                                                               std::size_t& alignedOffsetBytesOut,
                                                               std::size_t& nextOffsetBytesOut) noexcept {
    if (!isPowerOfTwoAlignment(alignmentBytes) || alignmentBytes > maximumSupportedFrameArenaAlignmentBytes) {
        return false;
    }
    if (currentOffsetBytes > capacityBytes) {
        return false;
    }
    const std::size_t remainingBytes = capacityBytes - currentOffsetBytes;
    const std::uintptr_t alignmentMask = static_cast<std::uintptr_t>(alignmentBytes - 1U);
    const std::uintptr_t currentAddress = baseAddress + static_cast<std::uintptr_t>(currentOffsetBytes);
    const std::size_t misalignedRemainder = static_cast<std::size_t>(currentAddress & alignmentMask);
    const std::size_t paddingBytes = misalignedRemainder == 0U ? 0U : (alignmentBytes - misalignedRemainder);
    if (paddingBytes > remainingBytes) {
        return false;
    }
    const std::size_t alignedOffsetBytes = currentOffsetBytes + paddingBytes;
    const std::size_t remainingAfterAlignmentBytes = remainingBytes - paddingBytes;
    if (requestedByteCount > remainingAfterAlignmentBytes) {
        return false;
    }
    alignedOffsetBytesOut = alignedOffsetBytes;
    nextOffsetBytesOut = alignedOffsetBytes + requestedByteCount;
    return true;
}

[[nodiscard]] inline bool pointerBelongsToAddressRange(const void* candidatePointer, const std::byte* basePointer,
                                                       std::size_t capacityBytes) noexcept {
    if (candidatePointer == nullptr || basePointer == nullptr || capacityBytes == 0U) {
        return false;
    }
    const auto candidateAddress = reinterpret_cast<std::uintptr_t>(candidatePointer);
    const auto baseAddress = reinterpret_cast<std::uintptr_t>(basePointer);
    return candidateAddress >= baseAddress && static_cast<std::size_t>(candidateAddress - baseAddress) < capacityBytes;
}

} // namespace derivean::engine::frameArena
