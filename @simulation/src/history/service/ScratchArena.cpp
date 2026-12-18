#include "history/service/ScratchArena.hpp"

#include "history/fn/AddressSanitizerPoisoning.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <new>
#include <utility>

namespace derivean::simulation::history {

ScratchArena::ScratchArena() noexcept : ScratchArena(defaultPagedArenaPageBytes, defaultMaximumArenaBytes) {
}

ScratchArena::ScratchArena(std::size_t initialCapacityBytes, std::size_t maximumCapacityBytes) noexcept
    : maximumCapacityBytes_(maximumCapacityBytes) {
    if (initialCapacityBytes > 0U && initialCapacityBytes <= maximumCapacityBytes_) {
        const std::size_t alignedCapacity = alignUpBytes(std::max(initialCapacityBytes, historyCacheLineAlignmentBytes),
                                                         historyCacheLineAlignmentBytes);
        if (alignedCapacity <= maximumCapacityBytes_) {
            static_cast<void>(allocatePrimaryBuffer(alignedCapacity));
        }
    }
}

ScratchArena::~ScratchArena() noexcept {
    releaseStorage();
}

ScratchArena::ScratchArena(ScratchArena&& other) noexcept
    : maximumCapacityBytes_(other.maximumCapacityBytes_), primaryStorage_(other.primaryStorage_),
      primaryCapacityBytes_(other.primaryCapacityBytes_), primaryOffsetBytes_(other.primaryOffsetBytes_),
      overflowAllocatedBytes_(other.overflowAllocatedBytes_), usedBytes_(other.usedBytes_),
      totalCommittedBytes_(other.totalCommittedBytes_), highWaterMarkBytes_(other.highWaterMarkBytes_),
      overflowBlocks_(std::move(other.overflowBlocks_)) {
    other.primaryStorage_ = nullptr;
    other.primaryCapacityBytes_ = 0U;
    other.primaryOffsetBytes_ = 0U;
    other.overflowAllocatedBytes_ = 0U;
    other.usedBytes_ = 0U;
    other.totalCommittedBytes_ = 0U;
    other.highWaterMarkBytes_ = 0U;
}

ScratchArena& ScratchArena::operator=(ScratchArena&& other) noexcept {
    if (this != &other) {
        releaseStorage();
        maximumCapacityBytes_ = other.maximumCapacityBytes_;
        primaryStorage_ = other.primaryStorage_;
        primaryCapacityBytes_ = other.primaryCapacityBytes_;
        primaryOffsetBytes_ = other.primaryOffsetBytes_;
        overflowAllocatedBytes_ = other.overflowAllocatedBytes_;
        usedBytes_ = other.usedBytes_;
        totalCommittedBytes_ = other.totalCommittedBytes_;
        highWaterMarkBytes_ = other.highWaterMarkBytes_;
        overflowBlocks_ = std::move(other.overflowBlocks_);
        other.primaryStorage_ = nullptr;
        other.primaryCapacityBytes_ = 0U;
        other.primaryOffsetBytes_ = 0U;
        other.overflowAllocatedBytes_ = 0U;
        other.usedBytes_ = 0U;
        other.totalCommittedBytes_ = 0U;
        other.highWaterMarkBytes_ = 0U;
    }
    return *this;
}

void ScratchArena::releaseOverflowBlocks() noexcept {
    for (OverflowBlock& block : overflowBlocks_) {
        if (block.storage != nullptr) {
            unpoisonMemoryRegion(block.storage, block.capacityBytes);
            ::operator delete(block.storage, std::align_val_t{historyCacheLineAlignmentBytes});
            totalCommittedBytes_ -= block.capacityBytes;
        }
    }
    overflowBlocks_.clear();
    overflowAllocatedBytes_ = 0U;
}

void ScratchArena::releaseStorage() noexcept {
    releaseOverflowBlocks();
    if (primaryStorage_ != nullptr) {
        unpoisonMemoryRegion(primaryStorage_, primaryCapacityBytes_);
        ::operator delete(primaryStorage_, std::align_val_t{historyCacheLineAlignmentBytes});
        primaryStorage_ = nullptr;
    }
    primaryCapacityBytes_ = 0U;
    primaryOffsetBytes_ = 0U;
    usedBytes_ = 0U;
    totalCommittedBytes_ = 0U;
}

bool ScratchArena::allocatePrimaryBuffer(std::size_t targetCapacityBytes) noexcept {
    if (targetCapacityBytes == 0U || targetCapacityBytes > maximumCapacityBytes_) {
        return false;
    }
    void* rawMemory =
        ::operator new(targetCapacityBytes, std::align_val_t{historyCacheLineAlignmentBytes}, std::nothrow);
    if (rawMemory == nullptr) {
        return false;
    }
    if (primaryStorage_ != nullptr) {
        unpoisonMemoryRegion(primaryStorage_, primaryCapacityBytes_);
        ::operator delete(primaryStorage_, std::align_val_t{historyCacheLineAlignmentBytes});
        totalCommittedBytes_ -= primaryCapacityBytes_;
    }
    primaryStorage_ = static_cast<std::byte*>(rawMemory);
    primaryCapacityBytes_ = targetCapacityBytes;
    primaryOffsetBytes_ = 0U;
    totalCommittedBytes_ += targetCapacityBytes;
    poisonMemoryRegion(primaryStorage_, primaryCapacityBytes_);
    return true;
}

void* ScratchArena::allocateBytes(std::size_t byteCount, std::size_t alignmentBytes) noexcept {
    if (byteCount == 0U || alignmentBytes == 0U || !std::has_single_bit(alignmentBytes)) {
        return nullptr;
    }
    const std::size_t effectiveAlignment = std::max(alignmentBytes, historyCacheLineAlignmentBytes);
    if (byteCount > maximumCapacityBytes_ || addressSanitizerRedzoneBytes > (maximumCapacityBytes_ - byteCount)) {
        return nullptr;
    }
    const std::size_t spanWithRedzone = byteCount + addressSanitizerRedzoneBytes;

    if (primaryStorage_ != nullptr) {
        const auto currentAddress = reinterpret_cast<std::uintptr_t>(primaryStorage_) + primaryOffsetBytes_;
        const std::uintptr_t alignedAddress = (currentAddress + (effectiveAlignment - 1U)) & ~(effectiveAlignment - 1U);
        const std::size_t alignedOffset =
            primaryOffsetBytes_ + static_cast<std::size_t>(alignedAddress - currentAddress);
        if (alignedOffset <= primaryCapacityBytes_ && spanWithRedzone <= (primaryCapacityBytes_ - alignedOffset)) {
            std::byte* resultPointer = primaryStorage_ + alignedOffset;
            unpoisonMemoryRegion(resultPointer, byteCount);
            primaryOffsetBytes_ = alignedOffset + spanWithRedzone;
            usedBytes_ += byteCount;
            highWaterMarkBytes_ = std::max(highWaterMarkBytes_, primaryOffsetBytes_ + overflowAllocatedBytes_);
            return resultPointer;
        }
    }

    const std::size_t extraAlignmentPadding = effectiveAlignment > historyCacheLineAlignmentBytes
                                                  ? (effectiveAlignment - historyCacheLineAlignmentBytes)
                                                  : 0U;
    if (extraAlignmentPadding > (maximumCapacityBytes_ - spanWithRedzone)) {
        return nullptr;
    }
    const std::size_t blockCapacity =
        alignUpBytes(spanWithRedzone + extraAlignmentPadding, historyCacheLineAlignmentBytes);

    if (primaryOffsetBytes_ == 0U && overflowBlocks_.empty() && blockCapacity <= maximumCapacityBytes_) {
        const std::size_t grownCapacity =
            std::min(maximumCapacityBytes_, std::max(blockCapacity, primaryCapacityBytes_ * 2U));
        if (allocatePrimaryBuffer(grownCapacity)) {
            return allocateBytes(byteCount, effectiveAlignment);
        }
        return nullptr;
    }

    if (totalCommittedBytes_ > maximumCapacityBytes_ ||
        blockCapacity > (maximumCapacityBytes_ - totalCommittedBytes_)) {
        return nullptr;
    }
    void* rawMemory = ::operator new(blockCapacity, std::align_val_t{historyCacheLineAlignmentBytes}, std::nothrow);
    if (rawMemory == nullptr) {
        return nullptr;
    }
    auto* blockPointer = static_cast<std::byte*>(rawMemory);
    poisonMemoryRegion(blockPointer, blockCapacity);
    overflowBlocks_.push_back(OverflowBlock{.storage = blockPointer, .capacityBytes = blockCapacity});
    totalCommittedBytes_ += blockCapacity;
    overflowAllocatedBytes_ += blockCapacity;

    const auto baseAddress = reinterpret_cast<std::uintptr_t>(blockPointer);
    const std::uintptr_t alignedAddress = (baseAddress + (effectiveAlignment - 1U)) & ~(effectiveAlignment - 1U);
    const std::size_t alignedOffset = static_cast<std::size_t>(alignedAddress - baseAddress);
    std::byte* resultPointer = blockPointer + alignedOffset;
    unpoisonMemoryRegion(resultPointer, byteCount);
    usedBytes_ += byteCount;
    highWaterMarkBytes_ = std::max(highWaterMarkBytes_, primaryOffsetBytes_ + overflowAllocatedBytes_);
    return resultPointer;
}

void ScratchArena::reset() noexcept {
    const bool hadOverflow = !overflowBlocks_.empty();
    releaseOverflowBlocks();
    primaryOffsetBytes_ = 0U;
    usedBytes_ = 0U;
    if (hadOverflow && highWaterMarkBytes_ > primaryCapacityBytes_ && highWaterMarkBytes_ <= maximumCapacityBytes_) {
        const std::size_t targetCapacity =
            std::min(maximumCapacityBytes_, alignUpBytes(highWaterMarkBytes_, historyCacheLineAlignmentBytes));
        static_cast<void>(allocatePrimaryBuffer(targetCapacity));
        return;
    }
    if (primaryStorage_ != nullptr) {
        poisonMemoryRegion(primaryStorage_, primaryCapacityBytes_);
    }
}

} // namespace derivean::simulation::history
