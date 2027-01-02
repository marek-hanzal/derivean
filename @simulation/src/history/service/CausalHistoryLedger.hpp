#pragma once

#include "history/constant/HistoryConstants.hpp"
#include "history/schema/CausalEventBatch.hpp"
#include "history/schema/HistoryConsumerCursor.hpp"
#include "history/schema/HistoryEventRecord.hpp"
#include "history/service/PagedHistoryChannel.hpp"

#include <cstddef>
#include <cstdint>
#include <expected>
#include <string>
#include <vector>

namespace derivean::simulation::history {

namespace detail {
extern template class PagedHistoryPageDirectory<HistoryEventRecord, defaultPagedHistoryChannelRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<HistoryEventRecord, defaultPagedHistoryChannelRecordsPerPage>;

// Run-owned central causal event log backed by a pointer-stable PagedHistoryChannel.
// Assigns canonical monotonic event identifiers, preserves atomic candidate rollback with zero
// ghost events, and answers causal DAG ancestor/descendant queries deterministically.
class CausalHistoryLedger final {
  public:
    CausalHistoryLedger() noexcept = default;
    explicit CausalHistoryLedger(std::size_t maximumRecordCount) noexcept;

    [[nodiscard]] std::expected<std::uint64_t, std::string> recordEvent(HistoryEventRecord eventRecord);

    // Validates local parent dependencies (rejecting out-of-range, self, cyclic, or cross-run references), sorts
    // deterministically in topological order by (time, phase, substep, stableLocalKey, index), and commits atomically:
    // any mandatory write failure rolls back the entire batch with zero partial orphan events.
    [[nodiscard]] std::expected<CommittedEventBatchResult, std::string> recordEventBatch(
        const CausalEventBatch& eventBatch, std::uint64_t runIdentifier = 0U, std::uint64_t publishSequence = 0U);

    void beginCandidate() noexcept;
    void commitCandidate() noexcept;
    void rollbackCandidate() noexcept;
    void clear() noexcept;

    [[nodiscard]] std::size_t publishedEventCount() const noexcept {
        return events_.publishedCount();
    }

    [[nodiscard]] std::size_t totalEventCount() const noexcept {
        return events_.size();
    }

    [[nodiscard]] std::uint64_t nextEventIdentifier() const noexcept {
        return nextEventIdentifier_;
    }

    [[nodiscard]] const PagedHistoryChannel<HistoryEventRecord>& channel() const noexcept {
        return events_;
    }

    [[nodiscard]] const HistoryEventRecord* findEventByIdentifier(std::uint64_t eventIdentifier) const noexcept;

    [[nodiscard]] const HistoryEventRecord* findPublishedEventByIdentifier(std::uint64_t eventIdentifier,
                                                                           std::size_t publishedLimit) const noexcept;

    [[nodiscard]] bool hasActiveCandidate() const noexcept {
        return candidateActive_;
    }

    // Walks causeEventIdentifier from immediate parent back to root (ordered parent -> root).
    [[nodiscard]] std::vector<HistoryEventRecord> collectCausalAncestors(std::uint64_t eventIdentifier) const;

    // Published-limit-bounded ancestor query strictly reading [0, min(publishedLimit, publishedCount)).
    [[nodiscard]] std::vector<HistoryEventRecord> collectPublishedCausalAncestors(std::uint64_t eventIdentifier,
                                                                                  std::size_t publishedLimit) const;

    // Collects all subsequent events whose causal ancestor chain reaches eventIdentifier in chronological order.
    [[nodiscard]] std::vector<HistoryEventRecord> collectCausalDescendants(std::uint64_t eventIdentifier) const;

    // Published-limit-bounded descendant query strictly reading [0, min(publishedLimit, publishedCount)).
    [[nodiscard]] std::vector<HistoryEventRecord> collectPublishedCausalDescendants(std::uint64_t eventIdentifier,
                                                                                    std::size_t publishedLimit) const;

    // Published-limit-bounded spatial query for all events bound to a concrete world SurfaceTile key.
    [[nodiscard]] std::vector<HistoryEventRecord> collectPublishedEventsForSurfaceTile(
        std::uint8_t surfaceTileFaceIndex, std::int32_t surfaceTileHorizontalIndex,
        std::int32_t surfaceTileVerticalIndex, std::size_t publishedLimit) const;

    template <typename Callback>
    std::size_t consumePublishedEventsUpTo(HistoryConsumerCursor& cursor, std::size_t publishedLimit,
                                           Callback&& callback) const {
        return events_.consumePublishedUpTo(cursor, publishedLimit,
                                            [&](std::size_t recordIndex, const HistoryEventRecord& record) {
                                                cursor.lastConsumedSubstep = record.position.substepIndex;
                                                callback(recordIndex, record);
                                            });
    }

    template <typename Callback>
    std::size_t consumePublishedEvents(HistoryConsumerCursor& cursor, Callback&& callback) const {
        return consumePublishedEventsUpTo(cursor, events_.publishedCount(), std::forward<Callback>(callback));
    }

  private:
    PagedHistoryChannel<HistoryEventRecord> events_;
    std::uint64_t nextEventIdentifier_ = 1U;
    std::uint64_t committedNextEventIdentifier_ = 1U;
    bool candidateActive_ = false;
};

} // namespace derivean::simulation::history
