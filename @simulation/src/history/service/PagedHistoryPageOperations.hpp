#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/fn/AddressSanitizerPoisoning.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstring>
#include <memory>
#include <new>
#include <type_traits>
#include <utility>

namespace derivean::simulation::history::detail {

template <typename Record, std::size_t RecordsPerPage> class PagedHistoryPageDirectory final {
  public:
    static constexpr std::size_t recordsPerPage = RecordsPerPage;
    static constexpr std::size_t pageAlignmentBytes =
        alignof(Record) > historyCacheLineAlignmentBytes ? alignof(Record) : historyCacheLineAlignmentBytes;
    static constexpr std::size_t pageByteCount = alignUpBytes(RecordsPerPage * sizeof(Record), pageAlignmentBytes);

    PagedHistoryPageDirectory() noexcept = default;

    ~PagedHistoryPageDirectory() noexcept {
        releaseAllPages();
    }

    PagedHistoryPageDirectory(const PagedHistoryPageDirectory& other) {
        if constexpr (std::is_trivially_copyable_v<Record>) {
            const std::size_t sourceCount = other.totalCount_;
            const std::size_t fullPages = (sourceCount + RecordsPerPage - 1U) / RecordsPerPage;
            for (std::size_t pageIndex = 0U; pageIndex < fullPages; ++pageIndex) {
                if (!ensurePageAllocated(pageIndex)) {
                    releaseAllPages();
                    throw std::bad_alloc();
                }
                const std::size_t pageRecordsCount = std::min(RecordsPerPage, sourceCount - pageIndex * RecordsPerPage);
                const std::size_t copyBytes = pageRecordsCount * sizeof(Record);
                Record* destination = loadPageRecords(pageIndex);
                const Record* source = other.loadPageRecords(pageIndex);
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

    PagedHistoryPageDirectory& operator=(const PagedHistoryPageDirectory& other) {
        if (this != &other) {
            PagedHistoryPageDirectory copy(other);
            *this = std::move(copy);
        }
        return *this;
    }

    PagedHistoryPageDirectory(PagedHistoryPageDirectory&& other) noexcept {
        transferBucketsFrom(other);
    }

    PagedHistoryPageDirectory& operator=(PagedHistoryPageDirectory&& other) noexcept {
        if (this != &other) {
            releaseAllPages();
            transferBucketsFrom(other);
        }
        return *this;
    }

    template <typename ValueType> [[nodiscard]] bool append(ValueType&& record) {
        const std::size_t pageIndex = totalCount_ / RecordsPerPage;
        const std::size_t slotIndex = totalCount_ % RecordsPerPage;
        if (!ensurePageAllocated(pageIndex)) {
            return false;
        }
        Record* destination = loadPageRecords(pageIndex) + slotIndex;
        unpoisonMemoryRegion(destination, sizeof(Record));
        std::construct_at(destination, std::forward<ValueType>(record));
        ++totalCount_;
        return true;
    }

    void truncateToCount(std::size_t targetCount) noexcept {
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

    void releaseAllPages() noexcept {
        truncateToCount(0U);
        for (std::size_t pageIndex = 0U; pageIndex < allocatedPageCount_; ++pageIndex) {
            Record* pageRecords = loadPageRecords(pageIndex);
            if (pageRecords != nullptr) {
                unpoisonMemoryRegion(pageRecords, pageByteCount);
                ::operator delete(pageRecords, std::align_val_t{pageAlignmentBytes});
            }
        }
        for (std::size_t bucketIndex = 0U; bucketIndex < bucketDirectoryCount; ++bucketIndex) {
            auto* bucket = pageBuckets_[bucketIndex].exchange(nullptr, std::memory_order_acq_rel);
            delete[] bucket;
        }
        allocatedPageCount_ = 0U;
    }

    [[nodiscard]] Record* loadPageRecords(std::size_t pageIndex) const noexcept {
        std::size_t bucketIndex = 0U;
        std::size_t offsetInBucket = 0U;
        decodePageDirectoryAddress(pageIndex, bucketIndex, offsetInBucket);
        const auto* bucket = pageBuckets_[bucketIndex].load(std::memory_order_acquire);
        return bucket[offsetInBucket].load(std::memory_order_acquire);
    }

    [[nodiscard]] Record& recordAt(std::size_t index) noexcept {
        return loadPageRecords(index / RecordsPerPage)[index % RecordsPerPage];
    }

    [[nodiscard]] const Record& recordAt(std::size_t index) const noexcept {
        return loadPageRecords(index / RecordsPerPage)[index % RecordsPerPage];
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return totalCount_;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept {
        return allocatedPageCount_;
    }

    [[nodiscard]] bool equals(const PagedHistoryPageDirectory& other) const {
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

  private:
    static constexpr std::size_t bucketDirectoryCount = 20U;
    static constexpr std::size_t maximumAddressablePages = (std::size_t{1U} << bucketDirectoryCount) - 1U;

    static void decodePageDirectoryAddress(std::size_t pageIndex, std::size_t& bucketIndexOut,
                                           std::size_t& offsetInBucketOut) noexcept {
        const std::size_t shifted = pageIndex + 1U;
        bucketIndexOut = static_cast<std::size_t>(std::bit_width(shifted) - 1U);
        offsetInBucketOut = shifted - (std::size_t{1U} << bucketIndexOut);
    }

    void transferBucketsFrom(PagedHistoryPageDirectory& other) noexcept {
        for (std::size_t bucketIndex = 0U; bucketIndex < bucketDirectoryCount; ++bucketIndex) {
            pageBuckets_[bucketIndex].store(
                other.pageBuckets_[bucketIndex].exchange(nullptr, std::memory_order_acq_rel),
                std::memory_order_release);
        }
        allocatedPageCount_ = other.allocatedPageCount_;
        totalCount_ = other.totalCount_;
        other.allocatedPageCount_ = 0U;
        other.totalCount_ = 0U;
    }

    [[nodiscard]] bool ensurePageAllocated(std::size_t pageIndex) noexcept {
        if (pageIndex < allocatedPageCount_) {
            return true;
        }
        if (pageIndex >= maximumAddressablePages) {
            return false;
        }
        std::size_t bucketIndex = 0U;
        std::size_t offsetInBucket = 0U;
        decodePageDirectoryAddress(pageIndex, bucketIndex, offsetInBucket);
        std::atomic<Record*>* bucket = pageBuckets_[bucketIndex].load(std::memory_order_relaxed);
        if (bucket == nullptr) {
            const std::size_t bucketCapacity = std::size_t{1U} << bucketIndex;
            bucket = new (std::nothrow) std::atomic<Record*>[bucketCapacity];
            if (bucket == nullptr) {
                return false;
            }
            for (std::size_t slot = 0U; slot < bucketCapacity; ++slot) {
                bucket[slot].store(nullptr, std::memory_order_relaxed);
            }
            pageBuckets_[bucketIndex].store(bucket, std::memory_order_release);
        }
        void* rawMemory = ::operator new(pageByteCount, std::align_val_t{pageAlignmentBytes}, std::nothrow);
        if (rawMemory == nullptr) {
            return false;
        }
        poisonMemoryRegion(rawMemory, pageByteCount);
        bucket[offsetInBucket].store(static_cast<Record*>(rawMemory), std::memory_order_release);
        allocatedPageCount_ = pageIndex + 1U;
        return true;
    }

    std::array<std::atomic<std::atomic<Record*>*>, bucketDirectoryCount> pageBuckets_{};
    std::size_t allocatedPageCount_ = 0U;
    std::size_t totalCount_ = 0U;
};

} // namespace derivean::simulation::history::detail
