#include "history/service/CausalHistoryLedger.hpp"

#include <unordered_set>

namespace derivean::simulation::history {

CausalHistoryLedger::CausalHistoryLedger(std::size_t maximumRecordCount) noexcept : events_(maximumRecordCount) {
}

std::expected<std::uint64_t, std::string> CausalHistoryLedger::recordEvent(HistoryEventRecord eventRecord) {
    const std::uint64_t assignedIdentifier = nextEventIdentifier_;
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

const HistoryEventRecord* CausalHistoryLedger::findEventByIdentifier(std::uint64_t eventIdentifier) const noexcept {
    if (eventIdentifier == invalidHistoryEventIdentifier || events_.empty()) {
        return nullptr;
    }
    const std::size_t index = events_.lowerBoundByKey(eventIdentifier, [](const HistoryEventRecord& record) noexcept {
        return record.eventIdentifier;
    });
    if (index >= events_.size()) {
        return nullptr;
    }
    const HistoryEventRecord& candidate = events_[index];
    return candidate.eventIdentifier == eventIdentifier ? &candidate : nullptr;
}

const HistoryEventRecord* CausalHistoryLedger::findPublishedEventByIdentifier(
    std::uint64_t eventIdentifier, std::size_t publishedLimit) const noexcept {
    const std::size_t effectiveLimit = std::min(publishedLimit, events_.publishedCount());
    if (eventIdentifier == invalidHistoryEventIdentifier || effectiveLimit == 0U) {
        return nullptr;
    }
    const std::size_t index = events_.lowerBoundByKeyPublished(
        eventIdentifier,
        [](const HistoryEventRecord& record) noexcept {
            return record.eventIdentifier;
        },
        effectiveLimit);
    if (index >= effectiveLimit) {
        return nullptr;
    }
    const HistoryEventRecord& candidate = events_[index];
    return candidate.eventIdentifier == eventIdentifier ? &candidate : nullptr;
}

std::vector<HistoryEventRecord> CausalHistoryLedger::collectCausalAncestors(std::uint64_t eventIdentifier) const {
    std::vector<HistoryEventRecord> ancestors;
    const HistoryEventRecord* current = findEventByIdentifier(eventIdentifier);
    if (current == nullptr) {
        return ancestors;
    }
    std::unordered_set<std::uint64_t> visitedIdentifiers;
    visitedIdentifiers.insert(current->eventIdentifier);
    std::uint64_t parentIdentifier = current->causeEventIdentifier;
    while (parentIdentifier != invalidHistoryEventIdentifier && !visitedIdentifiers.contains(parentIdentifier)) {
        const HistoryEventRecord* parent = findEventByIdentifier(parentIdentifier);
        if (parent == nullptr) {
            break;
        }
        ancestors.push_back(*parent);
        visitedIdentifiers.insert(parent->eventIdentifier);
        parentIdentifier = parent->causeEventIdentifier;
    }
    return ancestors;
}

std::vector<HistoryEventRecord> CausalHistoryLedger::collectCausalDescendants(std::uint64_t eventIdentifier) const {
    std::vector<HistoryEventRecord> descendants;
    if (eventIdentifier == invalidHistoryEventIdentifier || events_.empty()) {
        return descendants;
    }
    const std::size_t rootIndex =
        events_.lowerBoundByKey(eventIdentifier, [](const HistoryEventRecord& record) noexcept {
            return record.eventIdentifier;
        });
    if (rootIndex >= events_.size() || events_[rootIndex].eventIdentifier != eventIdentifier) {
        return descendants;
    }

    std::unordered_set<std::uint64_t> causalClosure;
    causalClosure.insert(eventIdentifier);
    for (std::size_t index = rootIndex + 1U; index < events_.size(); ++index) {
        const HistoryEventRecord& record = events_[index];
        if (record.causeEventIdentifier != invalidHistoryEventIdentifier &&
            causalClosure.contains(record.causeEventIdentifier)) {
            causalClosure.insert(record.eventIdentifier);
            descendants.push_back(record);
        }
    }
    return descendants;
}

} // namespace derivean::simulation::history
