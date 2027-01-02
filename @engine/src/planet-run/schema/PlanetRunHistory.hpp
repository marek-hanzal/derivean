#pragma once

#include "history/service/CausalHistoryLedger.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "planet-interval/schema/CommittedInterval.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <memory>
#include <utility>
#include <vector>

namespace derivean::simulation::history {
namespace detail {
extern template class PagedHistoryPageDirectory<engine::planetInterval::CommittedInterval,
                                                defaultPagedHistoryChannelRecordsPerPage>;
} // namespace detail
extern template class PagedHistoryChannel<engine::planetInterval::CommittedInterval,
                                          defaultPagedHistoryChannelRecordsPerPage>;
} // namespace derivean::simulation::history

namespace derivean::engine::planetRun {

using CommittedIntervalHistoryChannel = simulation::history::PagedHistoryChannel<planetInterval::CommittedInterval>;

// Run-scoped authoritative history owner holding the central causal event ledger and committed planetary intervals.
// Holds no Snapshot or MatterView references so HistoryView never pins superseded planetary snapshots.
struct PlanetRunHistory {
    std::uint64_t runIdentifier = 0U;
    simulation::history::CausalHistoryLedger ledger{};
    CommittedIntervalHistoryChannel intervals{};

    void beginCandidate() noexcept {
        ledger.beginCandidate();
        intervals.beginCandidate();
    }

    void commitCandidate() noexcept {
        ledger.commitCandidate();
        intervals.commitCandidate();
    }

    void rollbackCandidate() noexcept {
        ledger.rollbackCandidate();
        intervals.rollbackCandidate();
    }

    void clear() noexcept {
        ledger.clear();
        intervals.clear();
    }
};

// Encapsulated immutable read boundary published atomically alongside Snapshot inside RunStatus.
// Readers access strictly [0, publishedEventCount_) and [0, publishedIntervalCount_) across direct lookups,
// causal ancestor/descendant traversals, and consumer cursors without exposing mutable writer internals.
class HistoryView final {
  public:
    HistoryView() noexcept = default;

    [[nodiscard]] bool valid() const noexcept {
        return owner_ != nullptr && ledger_ != nullptr && intervals_ != nullptr;
    }

    [[nodiscard]] std::uint64_t runIdentifier() const noexcept {
        return runIdentifier_;
    }

    [[nodiscard]] std::uint64_t publishSequence() const noexcept {
        return publishSequence_;
    }

    [[nodiscard]] std::size_t publishedEventCount() const noexcept {
        return publishedEventCount_;
    }

    [[nodiscard]] std::size_t publishedIntervalCount() const noexcept {
        return publishedIntervalCount_;
    }

    [[nodiscard]] bool sharesRunHistoryOwnerWith(const HistoryView& other) const noexcept {
        return owner_ != nullptr && owner_ == other.owner_;
    }

    [[nodiscard]] const simulation::history::HistoryEventRecord* tryEventAt(std::size_t index) const noexcept {
        if (ledger_ == nullptr) {
            return nullptr;
        }
        const std::size_t safeLimit = std::min(publishedEventCount_, ledger_->publishedEventCount());
        return index < safeLimit ? &ledger_->channel()[index] : nullptr;
    }

    [[nodiscard]] const planetInterval::CommittedInterval* tryIntervalAt(std::size_t index) const noexcept {
        if (intervals_ == nullptr) {
            return nullptr;
        }
        const std::size_t safeLimit = std::min(publishedIntervalCount_, intervals_->publishedCount());
        return index < safeLimit ? &(*intervals_)[index] : nullptr;
    }

    [[nodiscard]] const simulation::history::HistoryEventRecord* findEventByIdentifier(
        std::uint64_t eventIdentifier) const noexcept {
        return ledger_ != nullptr ? ledger_->findPublishedEventByIdentifier(eventIdentifier, publishedEventCount_)
                                  : nullptr;
    }

    [[nodiscard]] std::vector<simulation::history::HistoryEventRecord> collectCausalAncestors(
        std::uint64_t eventIdentifier) const {
        if (ledger_ == nullptr) {
            return {};
        }
        return ledger_->collectPublishedCausalAncestors(eventIdentifier, publishedEventCount_);
    }

    [[nodiscard]] std::vector<simulation::history::HistoryEventRecord> collectCausalDescendants(
        std::uint64_t eventIdentifier) const {
        if (ledger_ == nullptr) {
            return {};
        }
        return ledger_->collectPublishedCausalDescendants(eventIdentifier, publishedEventCount_);
    }

    [[nodiscard]] std::vector<simulation::history::HistoryEventRecord> collectEventsForSurfaceTile(
        std::uint8_t surfaceTileFaceIndex, std::int32_t surfaceTileHorizontalIndex,
        std::int32_t surfaceTileVerticalIndex) const {
        if (ledger_ == nullptr) {
            return {};
        }
        return ledger_->collectPublishedEventsForSurfaceTile(surfaceTileFaceIndex, surfaceTileHorizontalIndex,
                                                             surfaceTileVerticalIndex, publishedEventCount_);
    }

    template <typename Callback>
    std::size_t consumeEvents(simulation::history::HistoryConsumerCursor& cursor, Callback&& callback) const {
        if (ledger_ == nullptr) {
            return 0U;
        }
        return ledger_->consumePublishedEventsUpTo(cursor, publishedEventCount_, std::forward<Callback>(callback));
    }

  private:
    friend HistoryView makeHistoryView(const std::shared_ptr<const PlanetRunHistory>& history,
                                       std::uint64_t publishSequence) noexcept;

    HistoryView(std::uint64_t runIdentifier, std::uint64_t publishSequence, std::size_t publishedEventCount,
                std::size_t publishedIntervalCount, const simulation::history::CausalHistoryLedger* ledger,
                const CommittedIntervalHistoryChannel* intervals,
                std::shared_ptr<const PlanetRunHistory> owner) noexcept
        : runIdentifier_(runIdentifier), publishSequence_(publishSequence), publishedEventCount_(publishedEventCount),
          publishedIntervalCount_(publishedIntervalCount), ledger_(ledger), intervals_(intervals),
          owner_(std::move(owner)) {
    }

    std::uint64_t runIdentifier_ = 0U;
    std::uint64_t publishSequence_ = 0U;
    std::size_t publishedEventCount_ = 0U;
    std::size_t publishedIntervalCount_ = 0U;
    const simulation::history::CausalHistoryLedger* ledger_ = nullptr;
    const CommittedIntervalHistoryChannel* intervals_ = nullptr;
    std::shared_ptr<const PlanetRunHistory> owner_{};
};

[[nodiscard]] inline HistoryView makeHistoryView(const std::shared_ptr<const PlanetRunHistory>& history,
                                                 std::uint64_t publishSequence) noexcept {
    if (!history) {
        return HistoryView{};
    }
    return HistoryView{
        history->runIdentifier,
        publishSequence,
        history->ledger.publishedEventCount(),
        history->intervals.publishedCount(),
        &history->ledger,
        &history->intervals,
        history,
    };
}

} // namespace derivean::engine::planetRun
