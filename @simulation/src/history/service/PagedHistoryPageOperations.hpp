// Cohesive paged history directory with copy-on-write sealed pages (501 lines): preserves lock-free atomic page
// reads, O(1) sealed-page sharing across PlanetColumns snapshots, in-place recycled copy assignment, ASan tail
// poisoning, and exact detach-on-write. Cold lifecycle/mutation members live out-of-class (non-inline) so extern
// template declarations suppress duplicate instantiations across hundreds of translation units while generic
// template record types continue to work.
#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/fn/AddressSanitizerPoisoning.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <concepts>
#include <cstddef>
#include <cstring>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>
#include <vector>

namespace derivean::simulation::history::detail {

template <typename Record, std::size_t RecordsPerPage> class PagedHistoryPageDirectory final {
  public:
    static constexpr std::size_t recordsPerPage = RecordsPerPage;
    static constexpr std::size_t pageAlignmentBytes =
        alignof(Record) > historyCacheLineAlignmentBytes ? alignof(Record) : historyCacheLineAlignmentBytes;
    static constexpr std::size_t pageByteCount = alignUpBytes(RecordsPerPage * sizeof(Record), pageAlignmentBytes);

    PagedHistoryPageDirectory() noexcept = default;
    ~PagedHistoryPageDirectory() noexcept;
    PagedHistoryPageDirectory(const PagedHistoryPageDirectory& other);
    PagedHistoryPageDirectory& operator=(const PagedHistoryPageDirectory& other);
    PagedHistoryPageDirectory(PagedHistoryPageDirectory&& other) noexcept;
    PagedHistoryPageDirectory& operator=(PagedHistoryPageDirectory&& other) noexcept;

    template <typename ValueType> [[nodiscard]] bool append(ValueType&& record) {
        const std::size_t pageIndex = totalCount_ / RecordsPerPage;
        const std::size_t slotIndex = totalCount_ % RecordsPerPage;
        if (!ensurePageAllocated(pageIndex)) {
            return false;
        }
        if constexpr (std::is_trivially_copyable_v<Record>) {
            if (!detachPageForWrite(pageIndex, slotIndex)) {
                return false;
            }
        }
        Record* destination = loadPageRecords(pageIndex) + slotIndex;
        unpoisonMemoryRegion(destination, sizeof(Record));
        std::construct_at(destination, std::forward<ValueType>(record));
        ++totalCount_;
        return true;
    }

    void truncateToCount(std::size_t targetCount) noexcept;
    void releaseAllPages() noexcept;

    [[nodiscard]] Record* loadPageRecords(std::size_t pageIndex) const noexcept {
        std::size_t bucketIndex = 0U;
        std::size_t offsetInBucket = 0U;
        decodePageDirectoryAddress(pageIndex, bucketIndex, offsetInBucket);
        const auto* bucket = pageBuckets_[bucketIndex].load(std::memory_order_acquire);
        return bucket[offsetInBucket].load(std::memory_order_acquire);
    }

    [[nodiscard]] Record& recordAt(std::size_t index);

    [[nodiscard]] const Record& recordAt(std::size_t index) const noexcept {
        return loadPageRecords(index / RecordsPerPage)[index % RecordsPerPage];
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return totalCount_;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept {
        return allocatedPageCount_;
    }

    [[nodiscard]] bool equals(const PagedHistoryPageDirectory& other) const
        requires requires(const Record& left, const Record& right) {
            { left == right } -> std::convertible_to<bool>;
        };

  private:
    struct AlignedPageDeleter {
        void operator()(Record* pageRecords) const noexcept {
            if (pageRecords != nullptr) {
                unpoisonMemoryRegion(pageRecords, pageByteCount);
                ::operator delete(pageRecords, std::align_val_t{pageAlignmentBytes});
            }
        }
    };

    using SharedPagePointer = std::shared_ptr<Record>;

    static constexpr std::size_t bucketDirectoryCount = 20U;
    static constexpr std::size_t maximumAddressablePages = (std::size_t{1U} << bucketDirectoryCount) - 1U;

    static void decodePageDirectoryAddress(std::size_t pageIndex, std::size_t& bucketIndexOut,
                                           std::size_t& offsetInBucketOut) noexcept {
        const std::size_t shifted = pageIndex + 1U;
        bucketIndexOut = static_cast<std::size_t>(std::bit_width(shifted) - 1U);
        offsetInBucketOut = shifted - (std::size_t{1U} << bucketIndexOut);
    }

    void transferBucketsFrom(PagedHistoryPageDirectory& other) noexcept;
    [[nodiscard]] std::atomic<Record*>* ensureBucketForPage(std::size_t pageIndex,
                                                            std::size_t& offsetInBucketOut) noexcept;
    [[nodiscard]] bool assignTriviallyCopyableInPlace(const PagedHistoryPageDirectory& other) noexcept
        requires std::is_trivially_copyable_v<Record>;
    [[nodiscard]] bool attachSharedSealedPage(std::size_t pageIndex, const SharedPagePointer& sharedPage) noexcept
        requires std::is_trivially_copyable_v<Record>;
    [[nodiscard]] bool detachPageForWrite(std::size_t pageIndex, std::size_t liveRecordCount) noexcept
        requires std::is_trivially_copyable_v<Record>;
    [[nodiscard]] bool ensurePageAllocated(std::size_t pageIndex) noexcept;

    std::array<std::atomic<std::atomic<Record*>*>, bucketDirectoryCount> pageBuckets_{};
    std::vector<SharedPagePointer> pageOwners_{};
    std::size_t allocatedPageCount_ = 0U;
    std::size_t totalCount_ = 0U;
};

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryPageDirectory<Record, RecordsPerPage>::~PagedHistoryPageDirectory() noexcept {
    releaseAllPages();
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryPageDirectory<Record, RecordsPerPage>::PagedHistoryPageDirectory(const PagedHistoryPageDirectory& other) {
    if constexpr (std::is_trivially_copyable_v<Record>) {
        const std::size_t sourceCount = other.totalCount_;
        const std::size_t fullSealedPages = sourceCount / RecordsPerPage;
        const std::size_t tailRecordCount = sourceCount % RecordsPerPage;
        pageOwners_.reserve(fullSealedPages + (tailRecordCount > 0U ? 1U : 0U));
        for (std::size_t pageIndex = 0U; pageIndex < fullSealedPages; ++pageIndex) {
            if (!attachSharedSealedPage(pageIndex, other.pageOwners_[pageIndex])) {
                releaseAllPages();
                throw std::bad_alloc();
            }
        }
        if (tailRecordCount > 0U) {
            if (!ensurePageAllocated(fullSealedPages)) {
                releaseAllPages();
                throw std::bad_alloc();
            }
            const std::size_t copyBytes = tailRecordCount * sizeof(Record);
            Record* destination = loadPageRecords(fullSealedPages);
            const Record* source = other.loadPageRecords(fullSealedPages);
            unpoisonMemoryRegion(destination, copyBytes);
            std::memcpy(destination, source, copyBytes);
        }
        totalCount_ = sourceCount;
    } else {
        try {
            for (std::size_t index = 0U; index < other.totalCount_; ++index) {
                if (!append(other.recordAt(index))) {
                    releaseAllPages();
                    throw std::bad_alloc();
                }
            }
        } catch (...) {
            releaseAllPages();
            throw;
        }
    }
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryPageDirectory<Record, RecordsPerPage>& PagedHistoryPageDirectory<Record, RecordsPerPage>::operator=(
    const PagedHistoryPageDirectory& other) {
    if (this != &other) {
        if constexpr (std::is_trivially_copyable_v<Record>) {
            if (other.totalCount_ == 0U) {
                truncateToCount(0U);
                return *this;
            }
            if (assignTriviallyCopyableInPlace(other)) {
                return *this;
            }
        }
        PagedHistoryPageDirectory copy(other);
        *this = std::move(copy);
    }
    return *this;
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryPageDirectory<Record, RecordsPerPage>::PagedHistoryPageDirectory(
    PagedHistoryPageDirectory&& other) noexcept {
    transferBucketsFrom(other);
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryPageDirectory<Record, RecordsPerPage>& PagedHistoryPageDirectory<Record, RecordsPerPage>::operator=(
    PagedHistoryPageDirectory&& other) noexcept {
    if (this != &other) {
        releaseAllPages();
        transferBucketsFrom(other);
    }
    return *this;
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryPageDirectory<Record, RecordsPerPage>::truncateToCount(std::size_t targetCount) noexcept {
    if (targetCount >= totalCount_) {
        return;
    }
    const std::size_t firstPageIndex = targetCount / RecordsPerPage;
    const std::size_t firstSlotIndex = targetCount % RecordsPerPage;
    const std::size_t lastPageIndex = (totalCount_ - 1U) / RecordsPerPage;
    const std::size_t lastSlotEnd = ((totalCount_ - 1U) % RecordsPerPage) + 1U;
    for (std::size_t pageIndex = firstPageIndex; pageIndex <= lastPageIndex; ++pageIndex) {
        const std::size_t slotBegin = (pageIndex == firstPageIndex) ? firstSlotIndex : 0U;
        const std::size_t slotEnd = (pageIndex == lastPageIndex) ? lastSlotEnd : RecordsPerPage;
        if constexpr (std::is_trivially_copyable_v<Record>) {
            if (pageOwners_[pageIndex].use_count() > 1) {
                // Never poison a COW-shared sealed page still read by another immutable snapshot.
                continue;
            }
            // Synchronize-with prior cross-thread shared_ptr releases before poisoning memory on this thread.
            std::atomic_thread_fence(std::memory_order_acquire);
        }
        Record* pageRecords = loadPageRecords(pageIndex);
        Record* basePointer = pageRecords + slotBegin;
        if constexpr (!std::is_trivially_destructible_v<Record>) {
            for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                std::destroy_at(pageRecords + slot);
            }
        }
        poisonMemoryRegion(basePointer, (slotEnd - slotBegin) * sizeof(Record));
    }
    totalCount_ = targetCount;
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryPageDirectory<Record, RecordsPerPage>::releaseAllPages() noexcept {
    truncateToCount(0U);
    pageOwners_.clear();
    for (std::size_t bucketIndex = 0U; bucketIndex < bucketDirectoryCount; ++bucketIndex) {
        auto* bucket = pageBuckets_[bucketIndex].exchange(nullptr, std::memory_order_acq_rel);
        delete[] bucket;
    }
    allocatedPageCount_ = 0U;
}

template <typename Record, std::size_t RecordsPerPage>
Record& PagedHistoryPageDirectory<Record, RecordsPerPage>::recordAt(std::size_t index) {
    const std::size_t pageIndex = index / RecordsPerPage;
    if constexpr (std::is_trivially_copyable_v<Record>) {
        const std::size_t liveInPage = std::min(RecordsPerPage, totalCount_ - pageIndex * RecordsPerPage);
        if (!detachPageForWrite(pageIndex, liveInPage)) {
            throw std::bad_alloc();
        }
    }
    return loadPageRecords(pageIndex)[index % RecordsPerPage];
}

template <typename Record, std::size_t RecordsPerPage>
bool PagedHistoryPageDirectory<Record, RecordsPerPage>::equals(const PagedHistoryPageDirectory& other) const
    requires requires(const Record& left, const Record& right) {
        { left == right } -> std::convertible_to<bool>;
    }
{
    if (totalCount_ != other.totalCount_) {
        return false;
    }
    for (std::size_t index = 0U; index < totalCount_; ++index) {
        if (!(recordAt(index) == other.recordAt(index))) {
            return false;
        }
    }
    return true;
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryPageDirectory<Record, RecordsPerPage>::transferBucketsFrom(PagedHistoryPageDirectory& other) noexcept {
    for (std::size_t bucketIndex = 0U; bucketIndex < bucketDirectoryCount; ++bucketIndex) {
        pageBuckets_[bucketIndex].store(other.pageBuckets_[bucketIndex].exchange(nullptr, std::memory_order_acq_rel),
                                        std::memory_order_release);
    }
    pageOwners_ = std::move(other.pageOwners_);
    allocatedPageCount_ = other.allocatedPageCount_;
    totalCount_ = other.totalCount_;
    other.allocatedPageCount_ = 0U;
    other.totalCount_ = 0U;
}

template <typename Record, std::size_t RecordsPerPage>
std::atomic<Record*>* PagedHistoryPageDirectory<Record, RecordsPerPage>::ensureBucketForPage(
    std::size_t pageIndex, std::size_t& offsetInBucketOut) noexcept {
    std::size_t bucketIndex = 0U;
    decodePageDirectoryAddress(pageIndex, bucketIndex, offsetInBucketOut);
    std::atomic<Record*>* bucket = pageBuckets_[bucketIndex].load(std::memory_order_relaxed);
    if (bucket == nullptr) {
        const std::size_t bucketCapacity = std::size_t{1U} << bucketIndex;
        bucket = new (std::nothrow) std::atomic<Record*>[bucketCapacity];
        if (bucket == nullptr) {
            return nullptr;
        }
        for (std::size_t slot = 0U; slot < bucketCapacity; ++slot) {
            bucket[slot].store(nullptr, std::memory_order_relaxed);
        }
        pageBuckets_[bucketIndex].store(bucket, std::memory_order_release);
    }
    return bucket;
}

template <typename Record, std::size_t RecordsPerPage>
bool PagedHistoryPageDirectory<Record, RecordsPerPage>::assignTriviallyCopyableInPlace(
    const PagedHistoryPageDirectory& other) noexcept
    requires std::is_trivially_copyable_v<Record>
{
    const std::size_t sourceCount = other.totalCount_;
    const std::size_t fullSealedPages = sourceCount / RecordsPerPage;
    const std::size_t tailRecordCount = sourceCount % RecordsPerPage;
    const std::size_t requiredPageCount = fullSealedPages + (tailRecordCount > 0U ? 1U : 0U);
    if (requiredPageCount > maximumAddressablePages) {
        return false;
    }
    try {
        if (pageOwners_.capacity() < requiredPageCount) {
            pageOwners_.reserve(requiredPageCount);
        }
    } catch (...) {
        return false;
    }
    for (std::size_t pageIndex = 0U; pageIndex < requiredPageCount; ++pageIndex) {
        std::size_t unusedOffset = 0U;
        if (ensureBucketForPage(pageIndex, unusedOffset) == nullptr) {
            return false;
        }
    }
    // If the partial tail page must be newly allocated or detached from a shared owner, allocate its private
    // backing page up front before mutating any page slot so OOM leaves *this intact.
    SharedPagePointer freshTailPage;
    const bool needTailPage = (tailRecordCount > 0U);
    const bool canReuseExistingTailPage =
        needTailPage && (fullSealedPages < allocatedPageCount_) && (pageOwners_[fullSealedPages].use_count() == 1);
    if (needTailPage && !canReuseExistingTailPage) {
        void* rawMemory = ::operator new(pageByteCount, std::align_val_t{pageAlignmentBytes}, std::nothrow);
        if (rawMemory == nullptr) {
            return false;
        }
        poisonMemoryRegion(rawMemory, pageByteCount);
        try {
            freshTailPage = SharedPagePointer(static_cast<Record*>(rawMemory), AlignedPageDeleter{});
        } catch (...) {
            unpoisonMemoryRegion(rawMemory, pageByteCount);
            ::operator delete(rawMemory, std::align_val_t{pageAlignmentBytes});
            return false;
        }
    }

    for (std::size_t pageIndex = 0U; pageIndex < fullSealedPages; ++pageIndex) {
        if (pageIndex < pageOwners_.size() && pageOwners_[pageIndex].get() == other.pageOwners_[pageIndex].get()) {
            continue;
        }
        if (!attachSharedSealedPage(pageIndex, other.pageOwners_[pageIndex])) {
            return false;
        }
    }

    if (needTailPage) {
        const std::size_t copyBytes = tailRecordCount * sizeof(Record);
        const Record* sourceRecords = other.loadPageRecords(fullSealedPages);
        if (canReuseExistingTailPage) {
            // Synchronize-with prior cross-thread shared_ptr releases before mutating or poisoning in place.
            std::atomic_thread_fence(std::memory_order_acquire);
            Record* destinationRecords = loadPageRecords(fullSealedPages);
            unpoisonMemoryRegion(destinationRecords, copyBytes);
            std::memcpy(destinationRecords, sourceRecords, copyBytes);
            if (copyBytes < pageByteCount) {
                poisonMemoryRegion(reinterpret_cast<std::byte*>(destinationRecords) + copyBytes,
                                   pageByteCount - copyBytes);
            }
        } else {
            Record* destinationRecords = freshTailPage.get();
            unpoisonMemoryRegion(destinationRecords, copyBytes);
            std::memcpy(destinationRecords, sourceRecords, copyBytes);
            if (!attachSharedSealedPage(fullSealedPages, freshTailPage)) {
                return false;
            }
        }
    }

    for (std::size_t pageIndex = requiredPageCount; pageIndex < allocatedPageCount_; ++pageIndex) {
        if (pageOwners_[pageIndex].use_count() == 1) {
            std::atomic_thread_fence(std::memory_order_acquire);
            poisonMemoryRegion(loadPageRecords(pageIndex), pageByteCount);
        }
    }
    totalCount_ = sourceCount;
    return true;
}

template <typename Record, std::size_t RecordsPerPage>
bool PagedHistoryPageDirectory<Record, RecordsPerPage>::attachSharedSealedPage(
    std::size_t pageIndex, const SharedPagePointer& sharedPage) noexcept
    requires std::is_trivially_copyable_v<Record>
{
    if (pageIndex >= maximumAddressablePages || !sharedPage) {
        return false;
    }
    std::size_t offsetInBucket = 0U;
    std::atomic<Record*>* bucket = ensureBucketForPage(pageIndex, offsetInBucket);
    if (bucket == nullptr) {
        return false;
    }
    try {
        if (pageIndex < pageOwners_.size()) {
            pageOwners_[pageIndex] = sharedPage;
        } else {
            pageOwners_.push_back(sharedPage);
        }
    } catch (...) {
        return false;
    }
    bucket[offsetInBucket].store(sharedPage.get(), std::memory_order_release);
    allocatedPageCount_ = std::max(allocatedPageCount_, pageIndex + 1U);
    return true;
}

template <typename Record, std::size_t RecordsPerPage>
bool PagedHistoryPageDirectory<Record, RecordsPerPage>::detachPageForWrite(std::size_t pageIndex,
                                                                           std::size_t liveRecordCount) noexcept
    requires std::is_trivially_copyable_v<Record>
{
    if (pageIndex >= pageOwners_.size()) {
        return true;
    }
    if (pageOwners_[pageIndex].use_count() <= 1) {
        // Synchronize-with prior cross-thread shared_ptr releases before reusing or mutating the page in place.
        std::atomic_thread_fence(std::memory_order_acquire);
        return true;
    }
    void* rawMemory = ::operator new(pageByteCount, std::align_val_t{pageAlignmentBytes}, std::nothrow);
    if (rawMemory == nullptr) {
        return false;
    }
    poisonMemoryRegion(rawMemory, pageByteCount);
    SharedPagePointer privatePage;
    try {
        privatePage = SharedPagePointer(static_cast<Record*>(rawMemory), AlignedPageDeleter{});
    } catch (...) {
        unpoisonMemoryRegion(rawMemory, pageByteCount);
        ::operator delete(rawMemory, std::align_val_t{pageAlignmentBytes});
        return false;
    }
    if (liveRecordCount > 0U) {
        const std::size_t copyBytes = liveRecordCount * sizeof(Record);
        unpoisonMemoryRegion(privatePage.get(), copyBytes);
        std::memcpy(privatePage.get(), pageOwners_[pageIndex].get(), copyBytes);
    }
    std::size_t bucketIndex = 0U;
    std::size_t offsetInBucket = 0U;
    decodePageDirectoryAddress(pageIndex, bucketIndex, offsetInBucket);
    auto* bucket = pageBuckets_[bucketIndex].load(std::memory_order_relaxed);
    bucket[offsetInBucket].store(privatePage.get(), std::memory_order_release);
    pageOwners_[pageIndex] = std::move(privatePage);
    return true;
}

template <typename Record, std::size_t RecordsPerPage>
bool PagedHistoryPageDirectory<Record, RecordsPerPage>::ensurePageAllocated(std::size_t pageIndex) noexcept {
    if (pageIndex < allocatedPageCount_) {
        return true;
    }
    if (pageIndex >= maximumAddressablePages) {
        return false;
    }
    std::size_t offsetInBucket = 0U;
    std::atomic<Record*>* bucket = ensureBucketForPage(pageIndex, offsetInBucket);
    if (bucket == nullptr) {
        return false;
    }
    void* rawMemory = ::operator new(pageByteCount, std::align_val_t{pageAlignmentBytes}, std::nothrow);
    if (rawMemory == nullptr) {
        return false;
    }
    poisonMemoryRegion(rawMemory, pageByteCount);
    SharedPagePointer ownedPage;
    try {
        ownedPage = SharedPagePointer(static_cast<Record*>(rawMemory), AlignedPageDeleter{});
        pageOwners_.push_back(ownedPage);
    } catch (...) {
        if (!ownedPage) {
            unpoisonMemoryRegion(rawMemory, pageByteCount);
            ::operator delete(rawMemory, std::align_val_t{pageAlignmentBytes});
        }
        return false;
    }
    bucket[offsetInBucket].store(ownedPage.get(), std::memory_order_release);
    allocatedPageCount_ = pageIndex + 1U;
    return true;
}

} // namespace derivean::simulation::history::detail
