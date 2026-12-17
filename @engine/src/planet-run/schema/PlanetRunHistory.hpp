#pragma once

#include "history/service/CausalHistoryLedger.hpp"
#include "history/service/PagedHistoryChannel.hpp"
#include "planet-interval/schema/CommittedInterval.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>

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

// Lightweight immutable read boundary published atomically alongside Snapshot inside RunStatus.
// Readers access strictly [0, publishedEventCount) and [0, publishedIntervalCount) without locks or snapshot pinning.
struct HistoryView {
    std::uint64_t runIdentifier = 0U;
    std::uint64_t publishSequence = 0U;
    std::size_t publishedEventCount = 0U;
    std::size_t publishedIntervalCount = 0U;
    const simulation::history::CausalHistoryLedger* ledger = nullptr;
    const CommittedIntervalHistoryChannel* intervals = nullptr;
    std::shared_ptr<const PlanetRunHistory> owner{};

    [[nodiscard]] bool valid() const noexcept {
        return owner != nullptr && ledger != nullptr && intervals != nullptr;
    }

    [[nodiscard]] const simulation::history::HistoryEventRecord* tryEventAt(std::size_t index) const noexcept {
        return (ledger != nullptr && index < publishedEventCount) ? &ledger->channel()[index] : nullptr;
    }

    [[nodiscard]] const planetInterval::CommittedInterval* tryIntervalAt(std::size_t index) const noexcept {
        return (intervals != nullptr && index < publishedIntervalCount) ? &(*intervals)[index] : nullptr;
    }

    [[nodiscard]] const simulation::history::HistoryEventRecord* findEventByIdentifier(
        std::uint64_t eventIdentifier) const noexcept {
        return ledger != nullptr ? ledger->findPublishedEventByIdentifier(eventIdentifier, publishedEventCount)
                                 : nullptr;
    }
};

[[nodiscard]] inline HistoryView makeHistoryView(const std::shared_ptr<const PlanetRunHistory>& history,
                                                 std::uint64_t publishSequence) noexcept {
    if (!history) {
        return HistoryView{};
    }
    return HistoryView{
        .runIdentifier = history->runIdentifier,
        .publishSequence = publishSequence,
        .publishedEventCount = history->ledger.publishedEventCount(),
        .publishedIntervalCount = history->intervals.publishedCount(),
        .ledger = &history->ledger,
        .intervals = &history->intervals,
        .owner = history,
    };
}

} // namespace derivean::engine::planetRun
