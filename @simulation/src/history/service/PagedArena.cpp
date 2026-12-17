#include "history/service/PagedArena.hpp"

#include "history/fn/AddressSanitizerPoisoning.hpp"

#include <algorithm>
#include <bit>
#include <cstdint>
#include <new>
#include <utility>

namespace derivean::simulation::history {
namespace {

[[nodiscard]] std::size_t computeAlignedOffsetInBuffer(const std::byte* basePointer, std::size_t currentOffset,
                                                       std::size_t alignmentBytes) noexcept {
    const auto currentAddress = reinterpret_cast<std::uintptr_t>(basePointer) + currentOffset;
    const std::uintptr_t alignedAddress = (currentAddress + (alignmentBytes - 1U)) & ~(alignmentBytes - 1U);
    return currentOffset + static_cast<std::size_t>(alignedAddress - currentAddress);
}

} // namespace

PagedArena::PagedArena(std::size_t pageBytes, std::size_t maximumArenaBytes) noexcept
    : pageBytes_(alignUpBytes(std::max(pageBytes, historyCacheLineAlignmentBytes), historyCacheLineAlignmentBytes)),
      maximumArenaBytes_(maximumArenaBytes) {
}

PagedArena::~PagedArena() noexcept {
    releaseAllPages();
}

PagedArena::PagedArena(PagedArena&& other) noexcept
    : pageBytes_(other.pageBytes_), maximumArenaBytes_(other.maximumArenaBytes_), pages_(std::move(other.pages_)),
      activePageIndex_(other.activePageIndex_), hasActivePage_(other.hasActivePage_), liveBytes_(other.liveBytes_),
      committedBytes_(other.committedBytes_) {
    other.activePageIndex_ = 0U;
    other.hasActivePage_ = false;
    other.liveBytes_ = 0U;
    other.committedBytes_ = 0U;
}

PagedArena& PagedArena::operator=(PagedArena&& other) noexcept {
    if (this != &other) {
        releaseAllPages();
        pageBytes_ = other.pageBytes_;
        maximumArenaBytes_ = other.maximumArenaBytes_;
        pages_ = std::move(other.pages_);
        activePageIndex_ = other.activePageIndex_;
        hasActivePage_ = other.hasActivePage_;
        liveBytes_ = other.liveBytes_;
        committedBytes_ = other.committedBytes_;
        other.activePageIndex_ = 0U;
        other.hasActivePage_ = false;
        other.liveBytes_ = 0U;
        other.committedBytes_ = 0U;
    }
    return *this;
}

void PagedArena::releaseAllPages() noexcept {
    for (Page& page : pages_) {
        if (page.storage != nullptr) {
            unpoisonMemoryRegion(page.storage, page.capacityBytes);
            ::operator delete(page.storage, std::align_val_t{historyCacheLineAlignmentBytes});
        }
    }
    pages_.clear();
    activePageIndex_ = 0U;
    hasActivePage_ = false;
    liveBytes_ = 0U;
    committedBytes_ = 0U;
}

void PagedArena::releasePagesAfter(std::size_t lastRetainedPageIndex) noexcept {
    const std::size_t firstRemovedIndex = lastRetainedPageIndex + 1U;
    if (firstRemovedIndex >= pages_.size()) {
        return;
    }
    for (std::size_t index = firstRemovedIndex; index < pages_.size(); ++index) {
        Page& page = pages_[index];
        if (page.storage != nullptr) {
            unpoisonMemoryRegion(page.storage, page.capacityBytes);
            ::operator delete(page.storage, std::align_val_t{historyCacheLineAlignmentBytes});
            committedBytes_ -= page.capacityBytes;
        }
    }
    pages_.resize(firstRemovedIndex);
}

bool PagedArena::acquireNextPage(std::size_t minimumCapacityBytes) noexcept {
    if (hasActivePage_) {
        const std::size_t nextIndex = activePageIndex_ + 1U;
        if (nextIndex < pages_.size() && pages_[nextIndex].capacityBytes >= minimumCapacityBytes) {
            activePageIndex_ = nextIndex;
            pages_[activePageIndex_].usedBytes = 0U;
            return true;
        }
        releasePagesAfter(activePageIndex_);
    } else if (!pages_.empty()) {
        if (pages_[0U].capacityBytes >= minimumCapacityBytes) {
            activePageIndex_ = 0U;
            hasActivePage_ = true;
            pages_[0U].usedBytes = 0U;
            return true;
        }
        releaseAllPages();
    }

    const std::size_t targetCapacity =
        alignUpBytes(std::max(pageBytes_, minimumCapacityBytes), historyCacheLineAlignmentBytes);
    if (targetCapacity == 0U || committedBytes_ > maximumArenaBytes_ ||
        targetCapacity > (maximumArenaBytes_ - committedBytes_)) {
        return false;
    }

    void* rawMemory = ::operator new(targetCapacity, std::align_val_t{historyCacheLineAlignmentBytes}, std::nothrow);
    if (rawMemory == nullptr) {
        return false;
    }
    auto* storagePointer = static_cast<std::byte*>(rawMemory);
    poisonMemoryRegion(storagePointer, targetCapacity);

    pages_.push_back(Page{
        .storage = storagePointer,
        .capacityBytes = targetCapacity,
        .usedBytes = 0U,
    });
    committedBytes_ += targetCapacity;
    activePageIndex_ = pages_.size() - 1U;
    hasActivePage_ = true;
    return true;
}

void* PagedArena::allocateBytes(std::size_t byteCount, std::size_t alignmentBytes) noexcept {
    if (byteCount == 0U || alignmentBytes == 0U || !std::has_single_bit(alignmentBytes)) {
        return nullptr;
    }
    const std::size_t effectiveAlignment = std::max(alignmentBytes, historyCacheLineAlignmentBytes);
    if (byteCount > maximumArenaBytes_ || addressSanitizerRedzoneBytes > (maximumArenaBytes_ - byteCount)) {
        return nullptr;
    }
    const std::size_t spanWithRedzone = byteCount + addressSanitizerRedzoneBytes;

    if (hasActivePage_) {
        Page& activePage = pages_[activePageIndex_];
        const std::size_t alignedOffset =
            computeAlignedOffsetInBuffer(activePage.storage, activePage.usedBytes, effectiveAlignment);
        if (alignedOffset <= activePage.capacityBytes &&
            spanWithRedzone <= (activePage.capacityBytes - alignedOffset)) {
            std::byte* resultPointer = activePage.storage + alignedOffset;
            unpoisonMemoryRegion(resultPointer, byteCount);
            activePage.usedBytes = alignedOffset + spanWithRedzone;
            liveBytes_ += byteCount;
            return resultPointer;
        }
    }

    const std::size_t extraAlignmentPadding = effectiveAlignment > historyCacheLineAlignmentBytes
                                                  ? (effectiveAlignment - historyCacheLineAlignmentBytes)
                                                  : 0U;
    if (extraAlignmentPadding > (maximumArenaBytes_ - spanWithRedzone)) {
        return nullptr;
    }
    const std::size_t requiredCapacity = spanWithRedzone + extraAlignmentPadding;
    if (!acquireNextPage(requiredCapacity)) {
        return nullptr;
    }

    Page& activePage = pages_[activePageIndex_];
    const std::size_t alignedOffset = computeAlignedOffsetInBuffer(activePage.storage, 0U, effectiveAlignment);
    if (alignedOffset > activePage.capacityBytes || spanWithRedzone > (activePage.capacityBytes - alignedOffset)) {
        return nullptr;
    }
    std::byte* resultPointer = activePage.storage + alignedOffset;
    unpoisonMemoryRegion(resultPointer, byteCount);
    activePage.usedBytes = alignedOffset + spanWithRedzone;
    liveBytes_ += byteCount;
    return resultPointer;
}

PagedArenaMark PagedArena::mark() const noexcept {
    if (!hasActivePage_ || pages_.empty()) {
        return PagedArenaMark{
            .pageIndex = 0U,
            .byteOffset = 0U,
            .liveBytes = 0U,
            .hasActivePage = false,
        };
    }
    return PagedArenaMark{
        .pageIndex = activePageIndex_,
        .byteOffset = pages_[activePageIndex_].usedBytes,
        .liveBytes = liveBytes_,
        .hasActivePage = true,
    };
}

void PagedArena::rollbackToMark(PagedArenaMark savedMark) noexcept {
    if (!hasActivePage_ || pages_.empty()) {
        return;
    }
    if (!savedMark.hasActivePage) {
        for (std::size_t index = 0U; index <= activePageIndex_; ++index) {
            if (pages_[index].usedBytes > 0U) {
                poisonMemoryRegion(pages_[index].storage, pages_[index].usedBytes);
                pages_[index].usedBytes = 0U;
            }
        }
        activePageIndex_ = 0U;
        hasActivePage_ = false;
        liveBytes_ = 0U;
        return;
    }
    if (savedMark.pageIndex > activePageIndex_ || savedMark.pageIndex >= pages_.size()) {
        return;
    }
    Page& targetPage = pages_[savedMark.pageIndex];
    if (savedMark.byteOffset > targetPage.usedBytes) {
        return;
    }
    if (targetPage.usedBytes > savedMark.byteOffset) {
        poisonMemoryRegion(targetPage.storage + savedMark.byteOffset, targetPage.usedBytes - savedMark.byteOffset);
        targetPage.usedBytes = savedMark.byteOffset;
    }
    for (std::size_t index = savedMark.pageIndex + 1U; index <= activePageIndex_; ++index) {
        if (pages_[index].usedBytes > 0U) {
            poisonMemoryRegion(pages_[index].storage, pages_[index].usedBytes);
            pages_[index].usedBytes = 0U;
        }
    }
    activePageIndex_ = savedMark.pageIndex;
    liveBytes_ = savedMark.liveBytes;
}

void PagedArena::reset() noexcept {
    rollbackToMark(PagedArenaMark{});
}

const void* PagedArena::pageBasePointer(std::size_t pageIndex) const noexcept {
    if (pageIndex >= pages_.size()) {
        return nullptr;
    }
    return pages_[pageIndex].storage;
}

} // namespace derivean::simulation::history
