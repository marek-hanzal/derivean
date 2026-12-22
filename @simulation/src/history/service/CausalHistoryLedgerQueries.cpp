#include "history/service/CausalHistoryLedger.hpp"

#include <algorithm>
#include <unordered_set>
#include <vector>

namespace derivean::simulation::history {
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

std::vector<HistoryEventRecord> CausalHistoryLedger::collectPublishedEventsForSurfaceTile(
    std::uint8_t surfaceTileFaceIndex, std::int32_t surfaceTileHorizontalIndex, std::int32_t surfaceTileVerticalIndex,
    std::size_t publishedLimit) const {
    const std::size_t effectiveLimit = std::min(publishedLimit, events_.publishedCount());
    std::vector<HistoryEventRecord> matches;
    for (std::size_t index = 0U; index < effectiveLimit; ++index) {
        const HistoryEventRecord& record = events_[index];
        if (record.carrier.hasSurfaceTileKey() && record.carrier.surfaceTileFaceIndex == surfaceTileFaceIndex &&
            record.carrier.surfaceTileHorizontalIndex == surfaceTileHorizontalIndex &&
            record.carrier.surfaceTileVerticalIndex == surfaceTileVerticalIndex) {
            matches.push_back(record);
        }
    }
    return matches;
}

} // namespace derivean::simulation::history
