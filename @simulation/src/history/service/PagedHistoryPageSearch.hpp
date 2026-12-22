#pragma once

#include "history/schema/HistoryConsumerCursor.hpp"
#include "history/service/PagedHistoryPageOperations.hpp"

#include <algorithm>
#include <atomic>
#include <cstddef>
#include <expected>
#include <stdexcept>
#include <string>
#include <utility>

namespace derivean::simulation::history::detail {

template <typename Record, std::size_t RecordsPerPage, typename ValueType>
[[nodiscard]] inline std::expected<std::size_t, std::string> appendChannelRecord(
    PagedHistoryPageDirectory<Record, RecordsPerPage>& storage, std::atomic<std::size_t>& publishedCount,
    std::size_t maximumRecordCount, bool candidateActive, ValueType&& record) {
    if (storage.size() >= maximumRecordCount) {
        return std::unexpected("PagedHistoryChannel technical safety record limit exceeded");
    }
    if (!storage.append(std::forward<ValueType>(record))) {
        return std::unexpected("PagedHistoryChannel failed to allocate aligned storage page");
    }
    if (!candidateActive) {
        publishedCount.store(storage.size(), std::memory_order_release);
    }
    return storage.size() - 1U;
}

template <typename Record, std::size_t RecordsPerPage>
[[nodiscard]] inline Record& checkedRecordAt(PagedHistoryPageDirectory<Record, RecordsPerPage>& storage,
                                             std::size_t index) {
    if (index >= storage.size()) {
        throw std::out_of_range("PagedHistoryChannel index out of range");
    }
    return storage.recordAt(index);
}

template <typename Record, std::size_t RecordsPerPage>
[[nodiscard]] inline const Record& checkedRecordAt(const PagedHistoryPageDirectory<Record, RecordsPerPage>& storage,
                                                   std::size_t index) {
    if (index >= storage.size()) {
        throw std::out_of_range("PagedHistoryChannel index out of range");
    }
    return storage.recordAt(index);
}

template <typename Record, std::size_t RecordsPerPage, typename Key, typename KeyProjection>
[[nodiscard]] inline std::size_t lowerBoundInPagedDirectory(
    const PagedHistoryPageDirectory<Record, RecordsPerPage>& storage, const Key& targetKey,
    KeyProjection&& keyProjection, std::size_t clampedLimit) {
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
        if (keyProjection(storage.loadPageRecords(middlePage)[lastSlotInPage]) < targetKey) {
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
    const Record* pageRecords = storage.loadPageRecords(lowPage);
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

template <typename Record, std::size_t RecordsPerPage, typename Callback>
inline std::size_t consumePublishedRecords(const PagedHistoryPageDirectory<Record, RecordsPerPage>& storage,
                                           const std::atomic<std::size_t>& publishedCount,
                                           HistoryConsumerCursor& cursor, std::size_t publishedLimit,
                                           Callback&& callback) {
    const std::size_t safePublishedCount = std::min(publishedLimit, publishedCount.load(std::memory_order_acquire));
    std::size_t consumedCount = 0U;
    while (cursor.nextRecordIndex < safePublishedCount) {
        const std::size_t recordIndex = cursor.nextRecordIndex;
        callback(recordIndex, storage.recordAt(recordIndex));
        ++cursor.nextRecordIndex;
        ++consumedCount;
    }
    return consumedCount;
}

} // namespace derivean::simulation::history::detail
