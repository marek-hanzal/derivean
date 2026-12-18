#pragma once

#include "history/schema/CausalEventBatch.hpp"

#include <cstdint>
#include <expected>
#include <string>

namespace derivean::engine::planetRun {

// Shared single-writer Day-Time causal event batch commit helper used by live bolide and live seismic domains.
template <class Controller, class StepOutcome, class BindCommittedIdentifiers>
[[nodiscard]] std::expected<simulation::history::CommittedEventBatchResult, std::string> commitPreparedLiveHistoryBatch(
    Controller& runController, std::uint64_t expectedRunIdentity, StepOutcome& outcome,
    BindCommittedIdentifiers&& bindCommittedIdentifiers) {
    if (outcome.mandatoryWriteFailed) {
        return std::unexpected(outcome.historyCommitError.empty() ? "Mandatory live history write failed"
                                                                  : outcome.historyCommitError);
    }
    if (outcome.pendingHistoryEvents.empty()) {
        return simulation::history::CommittedEventBatchResult{};
    }
    auto committed = runController.commitLiveEventsBatch(expectedRunIdentity, outcome.pendingHistoryEvents);
    if (!committed) {
        outcome.mandatoryWriteFailed = true;
        outcome.historyCommitError = committed.error();
        return committed;
    }
    outcome.skippedOptionalHistoryEventCount += committed->skippedOptionalEventCount;
    bindCommittedIdentifiers(*committed);
    outcome.pendingHistoryEvents.clear();
    outcome.pendingHistoryBindings.clear();
    return committed;
}

} // namespace derivean::engine::planetRun
