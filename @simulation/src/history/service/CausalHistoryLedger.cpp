#include "history/service/CausalHistoryLedger.hpp"

#include <algorithm>
#include <tuple>
#include <utility>
#include <vector>

namespace derivean::simulation::history {

CausalHistoryLedger::CausalHistoryLedger(std::size_t maximumRecordCount) noexcept : events_(maximumRecordCount) {
}

std::expected<std::uint64_t, std::string> CausalHistoryLedger::recordEvent(HistoryEventRecord eventRecord) {
    const std::uint64_t assignedIdentifier = nextEventIdentifier_;
    if (eventRecord.causeEventIdentifier != invalidHistoryEventIdentifier) {
        if (eventRecord.causeEventIdentifier >= assignedIdentifier) {
            return std::unexpected("CausalHistoryLedger rejected forward or self causeEventIdentifier reference");
        }
        const HistoryEventRecord* causeRecord = findEventByIdentifier(eventRecord.causeEventIdentifier);
        if (causeRecord == nullptr) {
            return std::unexpected("CausalHistoryLedger rejected missing causeEventIdentifier reference");
        }
        if (causeRecord->position.runIdentifier != 0U && eventRecord.position.runIdentifier != 0U &&
            causeRecord->position.runIdentifier != eventRecord.position.runIdentifier) {
            return std::unexpected("CausalHistoryLedger rejected cross-run causeEventIdentifier reference");
        }
    }
    eventRecord.eventIdentifier = assignedIdentifier;
    auto appended = events_.append(eventRecord);
    if (!appended) {
        return std::unexpected(std::move(appended.error()));
    }
    ++nextEventIdentifier_;
    if (!candidateActive_) {
        committedNextEventIdentifier_ = nextEventIdentifier_;
    }
    return assignedIdentifier;
}

std::expected<CommittedEventBatchResult, std::string> CausalHistoryLedger::recordEventBatch(
    const CausalEventBatch& eventBatch, std::uint64_t runIdentifier, std::uint64_t publishSequence) {
    CommittedEventBatchResult result{};
    result.publishSequence = publishSequence;
    const std::size_t entryCount = eventBatch.entries.size();
    if (entryCount == 0U) {
        return result;
    }

    std::vector<std::size_t> parentInDegrees(entryCount, 0U);
    std::vector<std::vector<std::size_t>> childrenByLocalIndex(entryCount);
    std::size_t mandatoryEntryCount = 0U;

    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        const LocalCausalEventEntry& entry = eventBatch.entries[entryIndex];
        if (entry.mandatory) {
            ++mandatoryEntryCount;
        }
        const std::uint64_t effectiveRunIdentifier =
            runIdentifier != 0U ? runIdentifier : entry.record.position.runIdentifier;
        if (entry.localCauseIndex != noLocalCauseEventIndex) {
            if (entry.localCauseIndex >= entryCount || entry.localCauseIndex == entryIndex) {
                return std::unexpected("CausalHistoryLedger rejected invalid or self localCauseIndex in event batch");
            }
            if (entry.record.causeEventIdentifier != invalidHistoryEventIdentifier) {
                return std::unexpected(
                    "CausalHistoryLedger rejected event batch entry specifying both local and global cause");
            }
            ++parentInDegrees[entryIndex];
            childrenByLocalIndex[entry.localCauseIndex].push_back(entryIndex);
        } else if (entry.record.causeEventIdentifier != invalidHistoryEventIdentifier) {
            if (entry.record.causeEventIdentifier >= nextEventIdentifier_) {
                return std::unexpected("CausalHistoryLedger rejected forward or self causeEventIdentifier reference");
            }
            const HistoryEventRecord* causeRecord = findEventByIdentifier(entry.record.causeEventIdentifier);
            if (causeRecord == nullptr) {
                return std::unexpected("CausalHistoryLedger rejected missing causeEventIdentifier reference");
            }
            if (causeRecord->position.runIdentifier != 0U && effectiveRunIdentifier != 0U &&
                causeRecord->position.runIdentifier != effectiveRunIdentifier) {
                return std::unexpected("CausalHistoryLedger rejected cross-run causeEventIdentifier reference");
            }
        }
    }

    const auto comesBeforeDeterministically = [&](std::size_t leftIndex, std::size_t rightIndex) noexcept {
        const auto& left = eventBatch.entries[leftIndex];
        const auto& right = eventBatch.entries[rightIndex];
        return std::tie(left.record.position.exactTimeSeconds, left.record.position.phaseIdentifier,
                        left.record.position.substepIndex, left.stableLocalKey, leftIndex) <
               std::tie(right.record.position.exactTimeSeconds, right.record.position.phaseIdentifier,
                        right.record.position.substepIndex, right.stableLocalKey, rightIndex);
    };

    std::vector<std::size_t> readyIndices;
    readyIndices.reserve(entryCount);
    for (std::size_t entryIndex = 0U; entryIndex < entryCount; ++entryIndex) {
        if (parentInDegrees[entryIndex] == 0U) {
            readyIndices.push_back(entryIndex);
        }
    }
    std::vector<std::size_t> topologicalOrder;
    topologicalOrder.reserve(entryCount);
    while (!readyIndices.empty()) {
        const auto nextIterator = std::ranges::min_element(readyIndices, comesBeforeDeterministically);
        const std::size_t selectedIndex = *nextIterator;
        readyIndices.erase(nextIterator);
        topologicalOrder.push_back(selectedIndex);
        for (const std::size_t childIndex : childrenByLocalIndex[selectedIndex]) {
            if (--parentInDegrees[childIndex] == 0U) {
                readyIndices.push_back(childIndex);
            }
        }
    }
    if (topologicalOrder.size() != entryCount) {
        return std::unexpected("CausalHistoryLedger rejected cyclic local cause references in event batch");
    }
    if (events_.size() + mandatoryEntryCount > events_.maximumRecordCount()) {
        return std::unexpected("PagedHistoryChannel technical safety record limit exceeded");
    }

    const bool openedLocalCandidate = !candidateActive_;
    const std::size_t savedEventCount = events_.size();
    const std::uint64_t savedNextIdentifier = nextEventIdentifier_;
    if (openedLocalCandidate) {
        beginCandidate();
    }
    const auto rollbackLocalBatch = [&]() noexcept {
        if (openedLocalCandidate) {
            rollbackCandidate();
        } else {
            events_.truncateUnpublishedTailTo(savedEventCount);
            nextEventIdentifier_ = savedNextIdentifier;
        }
    };

    result.assignedEventIdentifiers.assign(entryCount, invalidHistoryEventIdentifier);
    for (const std::size_t entryIndex : topologicalOrder) {
        const LocalCausalEventEntry& entry = eventBatch.entries[entryIndex];
        HistoryEventRecord record = entry.record;
        if (runIdentifier != 0U) {
            record.position.runIdentifier = runIdentifier;
        }
        if (publishSequence != 0U) {
            record.position.publishSequence = publishSequence;
        }
        if (entry.localCauseIndex != noLocalCauseEventIndex) {
            const std::uint64_t resolvedParentIdentifier = result.assignedEventIdentifiers[entry.localCauseIndex];
            if (resolvedParentIdentifier == invalidHistoryEventIdentifier) {
                if (entry.mandatory) {
                    rollbackLocalBatch();
                    return std::unexpected(
                        "CausalHistoryLedger rejected mandatory event whose optional local parent was skipped");
                }
                ++result.skippedOptionalEventCount;
                continue;
            }
            record.causeEventIdentifier = resolvedParentIdentifier;
        }
        auto recorded = recordEvent(record);
        if (!recorded) {
            if (entry.mandatory) {
                rollbackLocalBatch();
                return std::unexpected(std::move(recorded.error()));
            }
            ++result.skippedOptionalEventCount;
            continue;
        }
        result.assignedEventIdentifiers[entryIndex] = *recorded;
    }

    if (openedLocalCandidate) {
        commitCandidate();
    }
    return result;
}

void CausalHistoryLedger::beginCandidate() noexcept {
    if (!candidateActive_) {
        committedNextEventIdentifier_ = nextEventIdentifier_;
        events_.beginCandidate();
        candidateActive_ = true;
    }
}

void CausalHistoryLedger::commitCandidate() noexcept {
    events_.commitCandidate();
    committedNextEventIdentifier_ = nextEventIdentifier_;
    candidateActive_ = false;
}

void CausalHistoryLedger::rollbackCandidate() noexcept {
    events_.rollbackCandidate();
    nextEventIdentifier_ = committedNextEventIdentifier_;
    candidateActive_ = false;
}

void CausalHistoryLedger::clear() noexcept {
    events_.clear();
    nextEventIdentifier_ = 1U;
    committedNextEventIdentifier_ = 1U;
    candidateActive_ = false;
}

} // namespace derivean::simulation::history
