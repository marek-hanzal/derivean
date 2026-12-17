// Cohesive pointer-stable 64-byte-aligned paged history channel (~330 lines): append-only pages with O(1)
// candidate rollback, O(log pages) binary seek, consumer cursor reads, and ASan slot poisoning.
#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/fn/AddressSanitizerPoisoning.hpp"
#include "history/schema/HistoryConsumerCursor.hpp"
#include "history/service/PagedHistoryChannelIterator.hpp"

#include <algorithm>
#include <cstddef>
#include <expected>
#include <memory>
#include <new>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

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
        for (std::size_t index = 0U; index < other.totalCount_; ++index) {
            if (!appendInternal(other[index])) {
                releaseAllPages();
                throw std::bad_alloc();
            }
        }
        publishedCount_ = other.publishedCount_;
    }

    PagedHistoryChannel& operator=(const PagedHistoryChannel& other) {
        if (this != &other) {
            PagedHistoryChannel copy(other);
            *this = std::move(copy);
        }
        return *this;
    }

    PagedHistoryChannel(PagedHistoryChannel&& other) noexcept
        : pages_(std::move(other.pages_)), totalCount_(other.totalCount_), publishedCount_(other.publishedCount_),
          maximumRecordCount_(other.maximumRecordCount_), candidateActive_(other.candidateActive_) {
        other.totalCount_ = 0U;
        other.publishedCount_ = 0U;
        other.candidateActive_ = false;
    }

    PagedHistoryChannel& operator=(PagedHistoryChannel&& other) noexcept {
        if (this != &other) {
            releaseAllPages();
            pages_ = std::move(other.pages_);
            totalCount_ = other.totalCount_;
            publishedCount_ = other.publishedCount_;
            maximumRecordCount_ = other.maximumRecordCount_;
            candidateActive_ = other.candidateActive_;
            other.totalCount_ = 0U;
            other.publishedCount_ = 0U;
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
            publishedCount_ = totalCount_;
        }
        return totalCount_ - 1U;
    }

    void beginCandidate() noexcept {
        if (!candidateActive_) {
            publishedCount_ = totalCount_;
            candidateActive_ = true;
        }
    }

    void commitCandidate() noexcept {
        publishedCount_ = totalCount_;
        candidateActive_ = false;
    }

    void rollbackCandidate() noexcept {
        truncateToCount(publishedCount_);
        candidateActive_ = false;
    }

    void clear() noexcept {
        truncateToCount(0U);
        publishedCount_ = 0U;
        candidateActive_ = false;
    }

    [[nodiscard]] Record& operator[](std::size_t index) noexcept {
        return pages_[index / RecordsPerPage].records[index % RecordsPerPage];
    }

    [[nodiscard]] const Record& operator[](std::size_t index) const noexcept {
        return pages_[index / RecordsPerPage].records[index % RecordsPerPage];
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
        const std::size_t clampedLimit = std::min(recordLimit, totalCount_);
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
            if (keyProjection(pages_[middlePage].records[lastSlotInPage]) < targetKey) {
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
        std::size_t lowSlot = 0U;
        std::size_t highSlot = pageRecordCount;
        while (lowSlot < highSlot) {
            const std::size_t middleSlot = lowSlot + ((highSlot - lowSlot) / 2U);
            if (keyProjection(pages_[lowPage].records[middleSlot]) < targetKey) {
                lowSlot = middleSlot + 1U;
            } else {
                highSlot = middleSlot;
            }
        }
        return pageStartIndex + lowSlot;
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKey(const Key& targetKey, KeyProjection&& keyProjection) const {
        return lowerBoundByKey(targetKey, std::forward<KeyProjection>(keyProjection), totalCount_);
    }

    template <typename Callback>
    std::size_t consumePublished(HistoryConsumerCursor& cursor, Callback&& callback) const {
        std::size_t consumedCount = 0U;
        while (cursor.nextRecordIndex < publishedCount_) {
            const std::size_t recordIndex = cursor.nextRecordIndex;
            callback(recordIndex, (*this)[recordIndex]);
            ++cursor.nextRecordIndex;
            ++consumedCount;
        }
        return consumedCount;
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return totalCount_;
    }

    [[nodiscard]] std::size_t publishedCount() const noexcept {
        return publishedCount_;
    }

    [[nodiscard]] bool empty() const noexcept {
        return totalCount_ == 0U;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept {
        return pages_.size();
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
    struct Page {
        Record* records = nullptr;
    };

    template <typename ValueType> [[nodiscard]] bool appendInternal(ValueType&& record) {
        const std::size_t pageIndex = totalCount_ / RecordsPerPage;
        const std::size_t slotIndex = totalCount_ % RecordsPerPage;
        if (pageIndex >= pages_.size()) {
            void* rawMemory = ::operator new(pageByteCount, std::align_val_t{pageAlignmentBytes}, std::nothrow);
            if (rawMemory == nullptr) {
                return false;
            }
            poisonMemoryRegion(rawMemory, pageByteCount);
            pages_.push_back(Page{.records = static_cast<Record*>(rawMemory)});
        }
        Record* destination = pages_[pageIndex].records + slotIndex;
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
            Record* basePointer = pages_[pageIndex].records + slotBegin;
            if constexpr (!std::is_trivially_destructible_v<Record>) {
                for (std::size_t slot = slotBegin; slot < slotEnd; ++slot) {
                    std::destroy_at(pages_[pageIndex].records + slot);
                }
            }
            poisonMemoryRegion(basePointer, (slotEnd - slotBegin) * sizeof(Record));
        }
        totalCount_ = targetCount;
    }

    void releaseAllPages() noexcept {
        truncateToCount(0U);
        for (Page& page : pages_) {
            if (page.records != nullptr) {
                unpoisonMemoryRegion(page.records, pageByteCount);
                ::operator delete(page.records, std::align_val_t{pageAlignmentBytes});
            }
        }
        pages_.clear();
        publishedCount_ = 0U;
        candidateActive_ = false;
    }

    std::vector<Page> pages_{};
    std::size_t totalCount_ = 0U;
    std::size_t publishedCount_ = 0U;
    std::size_t maximumRecordCount_ = defaultMaximumTechnicalRecordsPerChannel;
    bool candidateActive_ = false;
};

} // namespace derivean::simulation::history
