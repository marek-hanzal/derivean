#include "history/service/CausalHistoryLedger.hpp"

#include <unordered_set>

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

namespace {

template <typename ResolveRecord>
[[nodiscard]] std::vector<HistoryEventRecord> walkCausalAncestors(std::uint64_t eventIdentifier,
                                                                  ResolveRecord&& resolveRecord) {
    std::vector<HistoryEventRecord> ancestors;
    const HistoryEventRecord* current = resolveRecord(eventIdentifier);
    if (current == nullptr) {
        return ancestors;
    }
    std::unordered_set<std::uint64_t> visitedIdentifiers;
    visitedIdentifiers.insert(current->eventIdentifier);
    std::uint64_t parentIdentifier = current->causeEventIdentifier;
    while (parentIdentifier != invalidHistoryEventIdentifier && !visitedIdentifiers.contains(parentIdentifier)) {
        const HistoryEventRecord* parent = resolveRecord(parentIdentifier);
        if (parent == nullptr) {
            break;
        }
        ancestors.push_back(*parent);
        visitedIdentifiers.insert(parent->eventIdentifier);
        parentIdentifier = parent->causeEventIdentifier;
    }
    return ancestors;
}

[[nodiscard]] std::vector<HistoryEventRecord> collectDescendantsWithinRange(
    const PagedHistoryChannel<HistoryEventRecord>& events, std::uint64_t eventIdentifier, std::size_t rootIndex,
    std::size_t endIndex) {
    std::vector<HistoryEventRecord> descendants;
    if (rootIndex >= endIndex || events[rootIndex].eventIdentifier != eventIdentifier) {
        return descendants;
    }
    std::unordered_set<std::uint64_t> causalClosure;
    causalClosure.insert(eventIdentifier);
    for (std::size_t index = rootIndex + 1U; index < endIndex; ++index) {
        const HistoryEventRecord& record = events[index];
        if (record.causeEventIdentifier != invalidHistoryEventIdentifier &&
            causalClosure.contains(record.causeEventIdentifier)) {
            causalClosure.insert(record.eventIdentifier);
            descendants.push_back(record);
        }
    }
    return descendants;
}

} // namespace

std::vector<HistoryEventRecord> CausalHistoryLedger::collectCausalAncestors(std::uint64_t eventIdentifier) const {
    return walkCausalAncestors(eventIdentifier, [&](std::uint64_t identifier) noexcept {
        return findEventByIdentifier(identifier);
    });
}

std::vector<HistoryEventRecord> CausalHistoryLedger::collectPublishedCausalAncestors(std::uint64_t eventIdentifier,
                                                                                     std::size_t publishedLimit) const {
    const std::size_t effectiveLimit = std::min(publishedLimit, events_.publishedCount());
    return walkCausalAncestors(eventIdentifier, [&](std::uint64_t identifier) noexcept {
        return findPublishedEventByIdentifier(identifier, effectiveLimit);
    });
}

std::vector<HistoryEventRecord> CausalHistoryLedger::collectCausalDescendants(std::uint64_t eventIdentifier) const {
    if (eventIdentifier == invalidHistoryEventIdentifier || events_.empty()) {
        return {};
    }
    const std::size_t rootIndex =
        events_.lowerBoundByKey(eventIdentifier, [](const HistoryEventRecord& record) noexcept {
            return record.eventIdentifier;
        });
    return collectDescendantsWithinRange(events_, eventIdentifier, rootIndex, events_.size());
}

std::vector<HistoryEventRecord> CausalHistoryLedger::collectPublishedCausalDescendants(
    std::uint64_t eventIdentifier, std::size_t publishedLimit) const {
    const std::size_t effectiveLimit = std::min(publishedLimit, events_.publishedCount());
    if (eventIdentifier == invalidHistoryEventIdentifier || effectiveLimit == 0U) {
        return {};
    }
    const std::size_t rootIndex = events_.lowerBoundByKeyPublished(
        eventIdentifier,
        [](const HistoryEventRecord& record) noexcept {
            return record.eventIdentifier;
        },
        effectiveLimit);
    return collectDescendantsWithinRange(events_, eventIdentifier, rootIndex, effectiveLimit);
}

} // namespace derivean::simulation::history
