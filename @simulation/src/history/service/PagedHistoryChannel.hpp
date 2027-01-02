// Cohesive pointer-stable paged history channel template (285 lines): lock-free published reads, O(1) candidate
// rollback, O(log pages) binary seek, and consumer cursors. Non-trivial lifecycle members live out-of-class
// (non-inline) so extern template declarations suppress redundant instantiations across translation units.
#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/schema/HistoryConsumerCursor.hpp"
#include "history/service/PagedHistoryChannelIterator.hpp"
#include "history/service/PagedHistoryPageOperations.hpp"
#include "history/service/PagedHistoryPageSearch.hpp"

#include <algorithm>
#include <atomic>
#include <concepts>
#include <cstddef>
#include <expected>
#include <string>
#include <utility>

namespace derivean::simulation::history {

// Pointer-stable 64-byte-aligned paged history channel backed by a non-reallocating power-of-2 bucket directory for
// lock-free concurrent published reads, O(1) candidate rollback, O(log pages) binary seek, and consumer cursor reads.
template <typename Record, std::size_t RecordsPerPage = defaultPagedHistoryChannelRecordsPerPage>
class PagedHistoryChannel final {
    static_assert(RecordsPerPage > 0U, "PagedHistoryChannel requires positive page capacity.");

  public:
    using Iterator = PagedHistoryChannelIterator<PagedHistoryChannel, Record, false>;
    using ConstIterator = PagedHistoryChannelIterator<PagedHistoryChannel, Record, true>;

    static constexpr std::size_t recordsPerPage = RecordsPerPage;
    static constexpr std::size_t pageAlignmentBytes =
        detail::PagedHistoryPageDirectory<Record, RecordsPerPage>::pageAlignmentBytes;
    static constexpr std::size_t pageByteCount =
        detail::PagedHistoryPageDirectory<Record, RecordsPerPage>::pageByteCount;

    PagedHistoryChannel() noexcept = default;
    explicit PagedHistoryChannel(std::size_t maximumRecordCount) noexcept;
    ~PagedHistoryChannel() noexcept;
    PagedHistoryChannel(const PagedHistoryChannel& other);
    PagedHistoryChannel& operator=(const PagedHistoryChannel& other);
    PagedHistoryChannel(PagedHistoryChannel&& other) noexcept;
    PagedHistoryChannel& operator=(PagedHistoryChannel&& other) noexcept;

    template <typename ValueType> [[nodiscard]] std::expected<std::size_t, std::string> append(ValueType&& record) {
        return detail::appendChannelRecord(storage_, publishedCount_, maximumRecordCount_, candidateActive_,
                                           std::forward<ValueType>(record));
    }

    void beginCandidate() noexcept;
    void commitCandidate() noexcept;
    void rollbackCandidate() noexcept;

    // Rolls back an uncommitted sub-batch inside an already open candidate without touching published records.
    void truncateUnpublishedTailTo(std::size_t targetCount) noexcept;
    void clear() noexcept;

    [[nodiscard]] Record& operator[](std::size_t index) {
        return storage_.recordAt(index);
    }

    [[nodiscard]] const Record& operator[](std::size_t index) const noexcept {
        return storage_.recordAt(index);
    }

    [[nodiscard]] Record& front() {
        return (*this)[0U];
    }

    [[nodiscard]] const Record& front() const noexcept {
        return (*this)[0U];
    }

    [[nodiscard]] Record& back() {
        return (*this)[storage_.size() - 1U];
    }

    [[nodiscard]] const Record& back() const noexcept {
        return (*this)[storage_.size() - 1U];
    }

    [[nodiscard]] const Record& at(std::size_t index) const {
        return detail::checkedRecordAt(storage_, index);
    }

    [[nodiscard]] Record& at(std::size_t index) {
        return detail::checkedRecordAt(storage_, index);
    }

    [[nodiscard]] const Record* tryAt(std::size_t index) const noexcept {
        return index < storage_.size() ? &(*this)[index] : nullptr;
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKey(const Key& targetKey, KeyProjection&& keyProjection,
                                              std::size_t recordLimit) const {
        return detail::lowerBoundInPagedDirectory(storage_, targetKey, std::forward<KeyProjection>(keyProjection),
                                                  std::min(recordLimit, storage_.size()));
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKey(const Key& targetKey, KeyProjection&& keyProjection) const {
        return detail::lowerBoundInPagedDirectory(storage_, targetKey, std::forward<KeyProjection>(keyProjection),
                                                  storage_.size());
    }

    template <typename Key, typename KeyProjection>
    [[nodiscard]] std::size_t lowerBoundByKeyPublished(const Key& targetKey, KeyProjection&& keyProjection,
                                                       std::size_t publishedLimit) const {
        const std::size_t safePublishedCount = publishedCount_.load(std::memory_order_acquire);
        return detail::lowerBoundInPagedDirectory(storage_, targetKey, std::forward<KeyProjection>(keyProjection),
                                                  std::min(publishedLimit, safePublishedCount));
    }

    template <typename Callback>
    std::size_t consumePublishedUpTo(HistoryConsumerCursor& cursor, std::size_t publishedLimit,
                                     Callback&& callback) const {
        return detail::consumePublishedRecords(storage_, publishedCount_, cursor, publishedLimit,
                                               std::forward<Callback>(callback));
    }

    template <typename Callback>
    std::size_t consumePublished(HistoryConsumerCursor& cursor, Callback&& callback) const {
        const std::size_t safePublishedCount = publishedCount_.load(std::memory_order_acquire);
        return consumePublishedUpTo(cursor, safePublishedCount, std::forward<Callback>(callback));
    }

    [[nodiscard]] std::size_t size() const noexcept {
        return storage_.size();
    }

    [[nodiscard]] std::size_t publishedCount() const noexcept {
        return publishedCount_.load(std::memory_order_acquire);
    }

    [[nodiscard]] bool empty() const noexcept {
        return storage_.size() == 0U;
    }

    [[nodiscard]] std::size_t pageCount() const noexcept {
        return storage_.pageCount();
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
        return Iterator(this, storage_.size());
    }

    [[nodiscard]] ConstIterator begin() const noexcept {
        return ConstIterator(this, 0U);
    }

    [[nodiscard]] ConstIterator end() const noexcept {
        return ConstIterator(this, storage_.size());
    }

    [[nodiscard]] ConstIterator cbegin() const noexcept {
        return begin();
    }

    [[nodiscard]] ConstIterator cend() const noexcept {
        return end();
    }

    [[nodiscard]] bool operator==(const PagedHistoryChannel& other) const
        requires requires(const Record& left, const Record& right) {
            { left == right } -> std::convertible_to<bool>;
        };

  private:
    detail::PagedHistoryPageDirectory<Record, RecordsPerPage> storage_{};
    std::atomic<std::size_t> publishedCount_{0U};
    std::size_t maximumRecordCount_ = defaultMaximumTechnicalRecordsPerChannel;
    bool candidateActive_ = false;
};

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryChannel<Record, RecordsPerPage>::PagedHistoryChannel(std::size_t maximumRecordCount) noexcept
    : maximumRecordCount_(maximumRecordCount) {
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryChannel<Record, RecordsPerPage>::~PagedHistoryChannel() noexcept = default;

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryChannel<Record, RecordsPerPage>::PagedHistoryChannel(const PagedHistoryChannel& other)
    : storage_(other.storage_), publishedCount_(other.publishedCount_.load(std::memory_order_acquire)),
      maximumRecordCount_(other.maximumRecordCount_), candidateActive_(other.candidateActive_) {
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryChannel<Record, RecordsPerPage>& PagedHistoryChannel<Record, RecordsPerPage>::operator=(
    const PagedHistoryChannel& other) {
    if (this != &other) {
        storage_ = other.storage_;
        publishedCount_.store(other.publishedCount_.load(std::memory_order_acquire), std::memory_order_release);
        maximumRecordCount_ = other.maximumRecordCount_;
        candidateActive_ = other.candidateActive_;
    }
    return *this;
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryChannel<Record, RecordsPerPage>::PagedHistoryChannel(PagedHistoryChannel&& other) noexcept
    : storage_(std::move(other.storage_)), publishedCount_(other.publishedCount_.load(std::memory_order_acquire)),
      maximumRecordCount_(other.maximumRecordCount_), candidateActive_(other.candidateActive_) {
    other.publishedCount_.store(0U, std::memory_order_release);
    other.candidateActive_ = false;
}

template <typename Record, std::size_t RecordsPerPage>
PagedHistoryChannel<Record, RecordsPerPage>& PagedHistoryChannel<Record, RecordsPerPage>::operator=(
    PagedHistoryChannel&& other) noexcept {
    if (this != &other) {
        storage_ = std::move(other.storage_);
        publishedCount_.store(other.publishedCount_.load(std::memory_order_acquire), std::memory_order_release);
        maximumRecordCount_ = other.maximumRecordCount_;
        candidateActive_ = other.candidateActive_;
        other.publishedCount_.store(0U, std::memory_order_release);
        other.candidateActive_ = false;
    }
    return *this;
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryChannel<Record, RecordsPerPage>::beginCandidate() noexcept {
    if (!candidateActive_) {
        publishedCount_.store(storage_.size(), std::memory_order_release);
        candidateActive_ = true;
    }
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryChannel<Record, RecordsPerPage>::commitCandidate() noexcept {
    publishedCount_.store(storage_.size(), std::memory_order_release);
    candidateActive_ = false;
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryChannel<Record, RecordsPerPage>::rollbackCandidate() noexcept {
    storage_.truncateToCount(publishedCount_.load(std::memory_order_acquire));
    candidateActive_ = false;
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryChannel<Record, RecordsPerPage>::truncateUnpublishedTailTo(std::size_t targetCount) noexcept {
    const std::size_t safePublishedCount = publishedCount_.load(std::memory_order_acquire);
    if (candidateActive_ && targetCount >= safePublishedCount && targetCount < storage_.size()) {
        storage_.truncateToCount(targetCount);
    }
}

template <typename Record, std::size_t RecordsPerPage>
void PagedHistoryChannel<Record, RecordsPerPage>::clear() noexcept {
    storage_.truncateToCount(0U);
    publishedCount_.store(0U, std::memory_order_release);
    candidateActive_ = false;
}

template <typename Record, std::size_t RecordsPerPage>
bool PagedHistoryChannel<Record, RecordsPerPage>::operator==(const PagedHistoryChannel& other) const
    requires requires(const Record& left, const Record& right) {
        { left == right } -> std::convertible_to<bool>;
    }
{
    return storage_.equals(other.storage_);
}

} // namespace derivean::simulation::history
