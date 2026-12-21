// Cohesive pointer-stable 64-byte-aligned paged history channel (~464 lines): append-only pages backed by a
// non-reallocating power-of-2 bucket directory for lock-free concurrent published reads, O(1) candidate rollback,
// O(log pages) binary seek, consumer cursor reads, and ASan slot poisoning.
#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/fn/AddressSanitizerPoisoning.hpp"
#include "history/schema/HistoryConsumerCursor.hpp"
#include "history/service/PagedHistoryChannelIterator.hpp"

#include <algorithm>
#include <array>
#include <atomic>
#include <bit>
#include <cstddef>
#include <cstring>
#include <expected>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>

namespace derivean::simulation::history {

template <typename Record, std::size_t RecordsPerPage = defaultPagedHistoryChannelRecordsPerPage>
class PagedHistoryChannel final {
    static_assert(RecordsPerPage > 0U, "PagedHistoryChannel requires positive page capacity.");

  public:
    using Iterator = PagedHistoryChannelIterator<PagedHistoryChannel, Record, false>;
    using ConstIterator = PagedHistoryChannelIterator<PagedHistoryChannel, Record, true>;

    static constexpr std::size_t recordsPerPage = RecordsPerPage;
    static constexpr std::size_t pageAlignmentBytes =
        alignof(Record) > historyCacheLineAlignmentBytes ? alignof(Record) : historyCacheLineAlignmentBytes;
    static constexpr std::size_t pageByteCount = alignUpBytes(RecordsPerPage * sizeof(Record), pageAlignmentBytes);

    PagedHistoryChannel() noexcept = default;

    explicit PagedHistoryChannel(std::size_t maximumRecordCount) noexcept : maximumRecordCount_(maximumRecordCount) {
    }

    ~PagedHistoryChannel() noexcept {
        releaseAllPages();
    }

    PagedHistoryChannel(const PagedHistoryChannel& other)
        : maximumRecordCount_(other.maximumRecordCount_), candidateActive_(other.candidateActive_) {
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
            for (std::size_t index = 0U; index < other.totalCount_; ++index) {
                if (!appendInternal(other[index])) {
                    releaseAllPages();
                    throw std::bad_alloc();
                }
            }
        }
        publishedCount_.store(other.publishedCount_.load(std::memory_order_acquire), std::memory_order_release);
    }

    PagedHistoryChannel& operator=(const PagedHistoryChannel& other) {
        if (this != &other) {
            PagedHistoryChannel copy(other);
            *this = std::move(copy);
        }
        return *this;
    }

    PagedHistoryChannel(PagedHistoryChannel&& other) noexcept
        : allocatedPageCount_(other.allocatedPageCount_), totalCount_(other.totalCount_),
          publishedCount_(other.publishedCount_.load(std::memory_order_acquire)),
          maximumRecordCount_(other.maximumRecordCount_), candidateActive_(other.candidateActive_) {
        for (std::size_t bucketIndex = 0U; bucketIndex < bucketDirectoryCount; ++bucketIndex) {
            pageBuckets_[bucketIndex].store(
                other.pageBuckets_[bucketIndex].exchange(nullptr, std::memory_order_acq_rel),
                std::memory_order_release);
        }
        other.allocatedPageCount_ = 0U;
        other.totalCount_ = 0U;
        other.publishedCount_.store(0U, std::memory_order_release);
        other.candidateActive_ = false;
    }

    PagedHistoryChannel& operator=(PagedHistoryChannel&& other) noexcept {
        if (this != &other) {
            releaseAllPages();
            for (std::size_t bucketIndex = 0U; bucketIndex < bucketDirectoryCount; ++bucketIndex) {
                pageBuckets_[bucketIndex].store(
                    other.pageBuckets_[bucketIndex].exchange(nullptr, std::memory_order_acq_rel),
                    std::memory_order_release);
            }
            allocatedPageCount_ = other.allocatedPageCount_;
            totalCount_ = other.totalCount_;
            publishedCount_.store(other.publishedCount_.load(std::memory_order_acquire), std::memory_order_release);
            maximumRecordCount_ = other.maximumRecordCount_;
            candidateActive_ = other.candidateActive_;
            other.allocatedPageCount_ = 0U;
            other.totalCount_ = 0U;
            other.publishedCount_.store(0U, std::memory_order_release);
            other.candidateActive_ = false;
        }
        return *this;
    }

    template <typename ValueType> [[nodiscard]] std::expected<std::size_t, std::string> append(ValueType&& record) {
        if (totalCount_ >= maximumRecordCount_) {
            return std::unexpected("PagedHistoryChannel technical safety record limit exceeded");
        }
        if (!appendInternal(std::forward<ValueType>(record))) {
            return std::unexpected("PagedHistoryChannel failed to allocate aligned storage page");
        }
        if (!candidateActive_) {
            publishedCount_.store(totalCount_, std::memory_order_release);
        }
        return totalCount_ - 1U;
    }

    void beginCandidate() noexcept {
        if (!candidateActive_) {
            publishedCount_.store(totalCount_, std::memory_order_release);
            candidateActive_ = true;
        }
    }

    void commitCandidate() noexcept {
        publishedCount_.store(totalCount_, std::memory_order_release);
        candidateActive_ = false;
    }

    void rollbackCandidate() noexcept {
        truncateToCount(publishedCount_.load(std::memory_order_acquire));
        candidateActive_ = false;
    }

    // Rolls back an uncommitted sub-batch inside an already open candidate without touching published records.
    void truncateUnpublishedTailTo(std::size_t targetCount) noexcept {
        const std::size_t safePublishedCount = publishedCount_.load(std::memory_order_acquire);
        if (candidateActive_ && targetCount >= safePublishedCount && targetCount < totalCount_) {
            truncateToCount(targetCount);
        }
    }

    void clear() noexcept {
        truncateToCount(0U);
        publishedCount_.store(0U, std::memory_order_release);
        candidateActive_ = false;
    }

    [[nodiscard]] Record& operator[](std::size_t index) noexcept {
        return loadPageRecords(index / RecordsPerPage)[index % RecordsPerPage];
    }

    [[nodiscard]] const Record& operator[](std::size_t index) const noexcept {
        return loadPageRecords(index / RecordsPerPage)[index % RecordsPerPage];
    }

    [[nodiscard]] Record& front() noexcept {
        return (*this)[0U];
    }

    [[nodiscard]] const Record& front() const noexcept {
        return (*this)[0U];
    }

    [[nodiscard]] Record& back() noexcept {
        return (*this)[totalCount_ - 1U];
    }

    [[nodiscard]] const Record& back() const noexcept {
        return (*this)[totalCount_ - 1U];
    }

    [[nodiscard]] const Record& at(std::size_t index) const {
        if (index >= totalCount_) {
            throw std::out_of_range("PagedHistoryChannel index out of range");
        }
        return (*this)[index];
    }

    [[nodiscard]] Record& at(std::size_t index) {
        if (index >= totalCount_) {
            throw std::out_of_range("PagedHistoryChannel index out of range");
        }
        return (*this)[index];
    }

    [[nodiscard]] const Record* tryAt(std::size_t index) const noexcept {
        return index < totalCount_ ? &(*this)[index] : nullptr;
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKey(const Key& targetKey, KeyProjection&& keyProjection,
                                              std::size_t recordLimit) const {
        return lowerBoundByKeyWithinLimit(targetKey, std::forward<KeyProjection>(keyProjection),
                                          std::min(recordLimit, totalCount_));
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKey(const Key& targetKey, KeyProjection&& keyProjection) const {
        return lowerBoundByKeyWithinLimit(targetKey, std::forward<KeyProjection>(keyProjection), totalCount_);
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKeyPublished(const Key& targetKey, KeyProjection&& keyProjection,
                                                       std::size_t publishedLimit) const {
        const std::size_t safePublishedCount = publishedCount_.load(std::memory_order_acquire);
        return lowerBoundByKeyWithinLimit(targetKey, std::forward<KeyProjection>(keyProjection),
                                          std::min(publishedLimit, safePublishedCount));
    }

    template <typename Callback>
    std::size_t consumePublishedUpTo(HistoryConsumerCursor& cursor, std::size_t publishedLimit,
                                     Callback&& callback) const {
        const std::size_t safePublishedCount =
            std::min(publishedLimit, publishedCount_.load(std::memory_order_acquire));
        std::size_t consumedCount = 0U;
        while (cursor.nextRecordIndex < safePublishedCount) {
            const std::size_t recordIndex = cursor.nextRecordIndex;
            callback(recordIndex, (*this)[recordIndex]);
            ++cursor.nextRecordIndex;
            ++consumedCount;
        }
        return consumedCount;
    }

    template <typename Callback>
    std::size_t consumePublished(HistoryConsumerCursor& cursor, Callback&& callback) const {
        const std::size_t safePublishedCount = publishedCount_.load(std::memory_order_acquire);
        return consumePublishedUpTo(cursor, safePublishedCount, std::forward<Callback>(callback));
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return totalCount_;
    }

    [[nodiscard]] std::size_t publishedCount() const noexcept {
        return publishedCount_.load(std::memory_order_acquire);
    }

    [[nodiscard]] bool empty() const noexcept {
        return totalCount_ == 0U;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept {
        return allocatedPageCount_;
    }

    [[nodiscard]] std::size_t maximumRecordCount() const noexcept {
        return maximumRecordCount_;
    }

    void setMaximumRecordCount(std::size_t maximumRecordCount) noexcept {
        maximumRecordCount_ = maximumRecordCount;
    }

    [[nodiscard]] bool hasActiveCandidate() const noexcept {
        return candidateActive_;
    }

    [[nodiscard]] Iterator begin() noexcept {
        return Iterator(this, 0U);
    }

    [[nodiscard]] Iterator end() noexcept {
        return Iterator(this, totalCount_);
    }

    [[nodiscard]] ConstIterator begin() const noexcept {
        return ConstIterator(this, 0U);
    }

    [[nodiscard]] ConstIterator end() const noexcept {
        return ConstIterator(this, totalCount_);
    }

    [[nodiscard]] ConstIterator cbegin() const noexcept {
        return begin();
    }

    [[nodiscard]] ConstIterator cend() const noexcept {
        return end();
    }

    [[nodiscard]] bool operator==(const PagedHistoryChannel& other) const {
        if (totalCount_ != other.totalCount_) {
            return false;
        }
        for (std::size_t index = 0U; index < totalCount_; ++index) {
            if (!((*this)[index] == other[index])) {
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

    [[nodiscard]] Record* loadPageRecords(std::size_t pageIndex) const noexcept {
        std::size_t bucketIndex = 0U;
        std::size_t offsetInBucket = 0U;
        decodePageDirectoryAddress(pageIndex, bucketIndex, offsetInBucket);
        const auto* bucket = pageBuckets_[bucketIndex].load(std::memory_order_acquire);
        return bucket[offsetInBucket].load(std::memory_order_acquire);
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKeyWithinLimit(const Key& targetKey, KeyProjection&& keyProjection,
                                                         std::size_t clampedLimit) const {
        if (clampedLimit == 0U) {
            return 0U;
        }
        const std::size_t activePageCount = (clampedLimit + RecordsPerPage - 1U) / RecordsPerPage;
        std::size_t lowPage = 0U;
        std::size_t highPage = activePageCount;
        while (lowPage < highPage) {
            const std::size_t middlePage = lowPage + ((highPage - lowPage) / 2U);
            const std::size_t lastSlotInPage =
                std::min((middlePage + 1U) * RecordsPerPage, clampedLimit) - (middlePage * RecordsPerPage) - 1U;
            if (keyProjection(loadPageRecords(middlePage)[lastSlotInPage]) < targetKey) {
                lowPage = middlePage + 1U;
            } else {
                highPage = middlePage;
            }
        }
        if (lowPage >= activePageCount) {
            return clampedLimit;
        }
        const std::size_t pageStartIndex = lowPage * RecordsPerPage;
        const std::size_t pageRecordCount = std::min(RecordsPerPage, clampedLimit - pageStartIndex);
        const Record* pageRecords = loadPageRecords(lowPage);
        std::size_t lowSlot = 0U;
        std::size_t highSlot = pageRecordCount;
        while (lowSlot < highSlot) {
            const std::size_t middleSlot = lowSlot + ((highSlot - lowSlot) / 2U);
            if (keyProjection(pageRecords[middleSlot]) < targetKey) {
                lowSlot = middleSlot + 1U;
            } else {
                highSlot = middleSlot;
            }
        }
        return pageStartIndex + lowSlot;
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

    template <typename ValueType> [[nodiscard]] bool appendInternal(ValueType&& record) {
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
        publishedCount_.store(0U, std::memory_order_release);
        candidateActive_ = false;
    }

    std::array<std::atomic<std::atomic<Record*>*>, bucketDirectoryCount> pageBuckets_{};
    std::size_t allocatedPageCount_ = 0U;
    std::size_t totalCount_ = 0U;
    std::atomic<std::size_t> publishedCount_{0U};
    std::size_t maximumRecordCount_ = defaultMaximumTechnicalRecordsPerChannel;
    bool candidateActive_ = false;
};

} // namespace derivean::simulation::history
