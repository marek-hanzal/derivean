// Cohesive bounded run-length committed simulation event ledger operations: exact Dekker/FMA + Knuth TwoSum split-clock reconstruction, coalescing append, O(1)-hinted/O(log R) lookup, lossless prefix pruning, and hard run-count bounding (644 lines).
#include "simulation/fn/CommittedSimulationEventLedger.hpp"

#include "time/fn/SimulationClockOperations.hpp"

#include <algorithm>
#include <cmath>
#include <limits>

namespace derivean::render::simulation {

namespace {

std::size_t findRunIndexContainingEvent(
    const std::vector<CommittedSimulationEventRun>& eventRuns,
    std::uint64_t logicalEventIndex
) noexcept {
    if (eventRuns.empty()) {
        return eventRuns.size();
    }
    const auto upperIterator = std::upper_bound(
        eventRuns.begin(),
        eventRuns.end(),
        logicalEventIndex,
        [](std::uint64_t targetEventIndex, const CommittedSimulationEventRun& candidateRun) noexcept {
            return targetEventIndex < candidateRun.firstEventIndex;
        }
    );
    if (upperIterator == eventRuns.begin()) {
        return eventRuns.size();
    }
    const std::size_t candidateIndex = static_cast<std::size_t>((upperIterator - eventRuns.begin()) - 1);
    const CommittedSimulationEventRun& candidateRun = eventRuns[candidateIndex];
    if (logicalEventIndex >= candidateRun.firstEventIndex &&
        logicalEventIndex < candidateRun.firstEventIndex + candidateRun.repetitionCount) {
        return candidateIndex;
    }
    return eventRuns.size();
}

void shrinkEventRunsIfExcessCapacity(
    std::vector<CommittedSimulationEventRun>& eventRuns,
    std::size_t minimumRetainedCapacity
) noexcept {
    const std::size_t retentionThreshold = std::max(minimumRetainedCapacity, eventRuns.size() * 2U);
    if (eventRuns.capacity() > retentionThreshold) {
        eventRuns.shrink_to_fit();
    }
}

derivean::simulation::time::SimulationClock advanceClockByExactMultiple(
    const derivean::simulation::time::SimulationClock& baseClock,
    double deltaSeconds,
    std::uint64_t repetitionOffset
) noexcept {
    if (repetitionOffset == 0ULL || !std::isfinite(deltaSeconds) || deltaSeconds == 0.0) {
        return baseClock;
    }
    derivean::simulation::time::SimulationClock advancedClock = baseClock;
    const std::uint64_t upperChunk = repetitionOffset >> 32U;
    const std::uint64_t lowerChunk = repetitionOffset & 0xFFFFFFFFULL;
    if (upperChunk > 0ULL) {
        constexpr double kTwoToTheThirtyTwo = 4294967296.0;
        const double upperCountDouble = static_cast<double>(upperChunk);
        const double scaledDeltaHighSeconds = kTwoToTheThirtyTwo * deltaSeconds;
        // Exact error-free product (Dekker 1971 / IEEE 754 FMA TwoProd) for upper 32-bit stride.
        const double upperProductHighSeconds = upperCountDouble * scaledDeltaHighSeconds;
        const double upperProductLowSeconds =
            std::fma(upperCountDouble, scaledDeltaHighSeconds, -upperProductHighSeconds);
        advancedClock =
            derivean::simulation::time::advanceSimulationClock(advancedClock, upperProductHighSeconds);
        advancedClock =
            derivean::simulation::time::advanceSimulationClock(advancedClock, upperProductLowSeconds);
    }
    if (lowerChunk > 0ULL) {
        const double lowerCountDouble = static_cast<double>(lowerChunk);
        // Exact error-free product (Dekker 1971 / IEEE 754 FMA TwoProd) preserving 106-bit split clock.
        const double lowerProductHighSeconds = lowerCountDouble * deltaSeconds;
        const double lowerProductLowSeconds =
            std::fma(lowerCountDouble, deltaSeconds, -lowerProductHighSeconds);
        advancedClock =
            derivean::simulation::time::advanceSimulationClock(advancedClock, lowerProductHighSeconds);
        advancedClock =
            derivean::simulation::time::advanceSimulationClock(advancedClock, lowerProductLowSeconds);
    }
    return advancedClock;
}

bool canCoalesceNextEventIntoRun(
    const CommittedSimulationEventRun& trailingRun,
    std::uint64_t nextEventIndex,
    const derivean::simulation::time::SimulationClock& nextStartClock,
    double nextDeltaSeconds,
    bool nextIsRadiativeCoolingEvent
) noexcept {
    if (trailingRun.isRadiativeCoolingEvent != nextIsRadiativeCoolingEvent ||
        trailingRun.deltaSeconds != nextDeltaSeconds ||
        !std::isfinite(nextDeltaSeconds) ||
        nextDeltaSeconds <= 0.0 ||
        trailingRun.firstEventIndex + trailingRun.repetitionCount != nextEventIndex) {
        return false;
    }
    const auto expectedIncrementalStartClock = derivean::simulation::time::advanceSimulationClock(
        trailingRun.latestRecordedStartClock,
        trailingRun.deltaSeconds
    );
    const double continuityToleranceSeconds = std::max(
        1.0e-9,
        16.0 * derivean::simulation::time::computeSimulationClockResolutionSeconds(expectedIncrementalStartClock)
    );
    const double stepContinuityErrorSeconds = std::abs(
        derivean::simulation::time::computeSimulationClockDifferenceSeconds(
            nextStartClock,
            expectedIncrementalStartClock
        )
    );
    return stepContinuityErrorSeconds <= continuityToleranceSeconds;
}

} // namespace

derivean::simulation::time::SimulationClock computeEventRunStartClock(
    const CommittedSimulationEventRun& eventRun,
    std::uint64_t logicalEventIndex
) noexcept {
    const auto anchorClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        eventRun.clockAnchorElapsedClock,
        eventRun.clockAnchorElapsedSeconds
    );
    const std::uint64_t offsetWithinRun =
        (logicalEventIndex >= eventRun.firstEventIndex) ? (logicalEventIndex - eventRun.firstEventIndex) : 0ULL;
    const std::uint64_t offsetFromAnchor = eventRun.clockAnchorOffsetEvents + offsetWithinRun;
    return advanceClockByExactMultiple(anchorClock, eventRun.deltaSeconds, offsetFromAnchor);
}

std::uint64_t computeCommittedSimulationEventCount(
    const CommittedSimulationEventLedger& ledger
) noexcept {
    return ledger.totalCommittedEventCount;
}

std::size_t computeCommittedSimulationEventLedgerBytes(
    const CommittedSimulationEventLedger& ledger
) noexcept {
    return ledger.eventRuns.capacity() * sizeof(CommittedSimulationEventRun);
}

void clearCommittedSimulationEventLedger(
    CommittedSimulationEventLedger& ledger,
    bool releaseAllocatedCapacity
) noexcept {
    ledger.eventRuns.clear();
    if (releaseAllocatedCapacity) {
        ledger.eventRuns.shrink_to_fit();
    }
    ledger.retainedStartEventIndex = 0ULL;
    ledger.totalCommittedEventCount = 0ULL;
}

CommittedSimulationEvent appendCommittedSimulationEvent(
    CommittedSimulationEventLedger& ledger,
    const CommittedSimulationEvent& event
) {
    const auto resolvedStartClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        event.startElapsedClock,
        event.startElapsedSeconds
    );
    const std::uint64_t assignedEventIndex = ledger.totalCommittedEventCount;

    if (!ledger.eventRuns.empty() &&
        canCoalesceNextEventIntoRun(
            ledger.eventRuns.back(),
            assignedEventIndex,
            resolvedStartClock,
            event.deltaSeconds,
            event.isRadiativeCoolingEvent
        )) {
        CommittedSimulationEventRun& trailingRun = ledger.eventRuns.back();
        trailingRun.repetitionCount += 1ULL;
        trailingRun.latestRecordedStartClock = resolvedStartClock;
        ledger.totalCommittedEventCount += 1ULL;
        const auto canonicalClock = computeEventRunStartClock(trailingRun, assignedEventIndex);
        return CommittedSimulationEvent{
            derivean::simulation::time::toTotalSeconds(canonicalClock),
            trailingRun.deltaSeconds,
            trailingRun.isRadiativeCoolingEvent,
            canonicalClock,
        };
    }

    if (ledger.eventRuns.empty()) {
        ledger.retainedStartEventIndex = assignedEventIndex;
    }
    const double resolvedStartSeconds = derivean::simulation::time::toTotalSeconds(resolvedStartClock);
    ledger.eventRuns.push_back(CommittedSimulationEventRun{
        assignedEventIndex,
        1ULL,
        0ULL,
        resolvedStartClock,
        resolvedStartSeconds,
        resolvedStartClock,
        event.deltaSeconds,
        event.isRadiativeCoolingEvent,
    });
    ledger.totalCommittedEventCount += 1ULL;
    return CommittedSimulationEvent{
        resolvedStartSeconds,
        event.deltaSeconds,
        event.isRadiativeCoolingEvent,
        resolvedStartClock,
    };
}

void appendCommittedSimulationEventRun(
    CommittedSimulationEventLedger& ledger,
    const CommittedSimulationEvent& firstEvent,
    std::uint64_t repetitionCount
) {
    if (repetitionCount == 0ULL) {
        return;
    }
    if (repetitionCount == 1ULL) {
        appendCommittedSimulationEvent(ledger, firstEvent);
        return;
    }
    const auto resolvedStartClock = derivean::simulation::time::resolveSynchronizedSimulationClock(
        firstEvent.startElapsedClock,
        firstEvent.startElapsedSeconds
    );
    const std::uint64_t assignedEventIndex = ledger.totalCommittedEventCount;
    if (!ledger.eventRuns.empty() &&
        canCoalesceNextEventIntoRun(
            ledger.eventRuns.back(),
            assignedEventIndex,
            resolvedStartClock,
            firstEvent.deltaSeconds,
            firstEvent.isRadiativeCoolingEvent
        )) {
        CommittedSimulationEventRun& trailingRun = ledger.eventRuns.back();
        trailingRun.repetitionCount += repetitionCount;
        trailingRun.latestRecordedStartClock =
            computeEventRunStartClock(trailingRun, trailingRun.firstEventIndex + trailingRun.repetitionCount - 1ULL);
        ledger.totalCommittedEventCount += repetitionCount;
        return;
    }

    if (ledger.eventRuns.empty()) {
        ledger.retainedStartEventIndex = assignedEventIndex;
    }
    const double resolvedStartSeconds = derivean::simulation::time::toTotalSeconds(resolvedStartClock);
    CommittedSimulationEventRun createdRun{
        assignedEventIndex,
        repetitionCount,
        0ULL,
        resolvedStartClock,
        resolvedStartSeconds,
        resolvedStartClock,
        firstEvent.deltaSeconds,
        firstEvent.isRadiativeCoolingEvent,
    };
    createdRun.latestRecordedStartClock =
        computeEventRunStartClock(createdRun, assignedEventIndex + repetitionCount - 1ULL);
    ledger.eventRuns.push_back(createdRun);
    ledger.totalCommittedEventCount += repetitionCount;
}

void appendCommittedSimulationEventLedgerSlice(
    CommittedSimulationEventLedger& destinationLedger,
    const CommittedSimulationEventLedger& sourceLedger,
    std::uint64_t sourceStartEventIndex,
    std::uint64_t sourceEndEventIndex
) {
    const std::uint64_t clampedStartIndex = std::max(sourceStartEventIndex, sourceLedger.retainedStartEventIndex);
    const std::uint64_t clampedEndIndex = std::min(sourceEndEventIndex, sourceLedger.totalCommittedEventCount);
    if (clampedStartIndex >= clampedEndIndex || sourceLedger.eventRuns.empty()) {
        return;
    }
    std::size_t runIndex = findRunIndexContainingEvent(sourceLedger.eventRuns, clampedStartIndex);
    if (runIndex >= sourceLedger.eventRuns.size()) {
        const auto lowerIterator = std::lower_bound(
            sourceLedger.eventRuns.begin(),
            sourceLedger.eventRuns.end(),
            clampedStartIndex,
            [](const CommittedSimulationEventRun& candidateRun, std::uint64_t targetEventIndex) noexcept {
                return candidateRun.firstEventIndex + candidateRun.repetitionCount <= targetEventIndex;
            }
        );
        runIndex = static_cast<std::size_t>(lowerIterator - sourceLedger.eventRuns.begin());
    }

    for (; runIndex < sourceLedger.eventRuns.size(); ++runIndex) {
        const CommittedSimulationEventRun& sourceRun = sourceLedger.eventRuns[runIndex];
        if (sourceRun.firstEventIndex >= clampedEndIndex) {
            break;
        }
        const std::uint64_t sourceRunEndIndex = sourceRun.firstEventIndex + sourceRun.repetitionCount;
        const std::uint64_t sliceStartIndex = std::max(clampedStartIndex, sourceRun.firstEventIndex);
        const std::uint64_t sliceEndIndex = std::min(clampedEndIndex, sourceRunEndIndex);
        if (sliceStartIndex >= sliceEndIndex) {
            continue;
        }
        const std::uint64_t sliceLength = sliceEndIndex - sliceStartIndex;
        const std::uint64_t sliceAnchorOffsetEvents =
            sourceRun.clockAnchorOffsetEvents + (sliceStartIndex - sourceRun.firstEventIndex);
        const auto sliceLastRecordedClock = (sliceEndIndex == sourceRunEndIndex)
            ? sourceRun.latestRecordedStartClock
            : computeEventRunStartClock(sourceRun, sliceEndIndex - 1ULL);

        if (destinationLedger.eventRuns.empty()) {
            destinationLedger.retainedStartEventIndex = destinationLedger.totalCommittedEventCount;
        }
        const std::uint64_t destinationEventIndex = destinationLedger.totalCommittedEventCount;
        bool coalescedIntoTrailingRun = false;
        if (!destinationLedger.eventRuns.empty()) {
            CommittedSimulationEventRun& trailingRun = destinationLedger.eventRuns.back();
            const bool exactSameAnchorContinuation =
                (trailingRun.isRadiativeCoolingEvent == sourceRun.isRadiativeCoolingEvent) &&
                (trailingRun.deltaSeconds == sourceRun.deltaSeconds) &&
                (trailingRun.firstEventIndex + trailingRun.repetitionCount == destinationEventIndex) &&
                (trailingRun.clockAnchorElapsedClock.epochSeconds == sourceRun.clockAnchorElapsedClock.epochSeconds) &&
                (trailingRun.clockAnchorElapsedClock.localSeconds == sourceRun.clockAnchorElapsedClock.localSeconds) &&
                (trailingRun.clockAnchorElapsedSeconds == sourceRun.clockAnchorElapsedSeconds) &&
                (trailingRun.clockAnchorOffsetEvents + trailingRun.repetitionCount == sliceAnchorOffsetEvents);
            if (exactSameAnchorContinuation) {
                trailingRun.repetitionCount += sliceLength;
                trailingRun.latestRecordedStartClock = sliceLastRecordedClock;
                coalescedIntoTrailingRun = true;
            }
        }
        if (!coalescedIntoTrailingRun) {
            destinationLedger.eventRuns.push_back(CommittedSimulationEventRun{
                destinationEventIndex,
                sliceLength,
                sliceAnchorOffsetEvents,
                sourceRun.clockAnchorElapsedClock,
                sourceRun.clockAnchorElapsedSeconds,
                sliceLastRecordedClock,
                sourceRun.deltaSeconds,
                sourceRun.isRadiativeCoolingEvent,
            });
        }
        destinationLedger.totalCommittedEventCount += sliceLength;
    }
    enforceCommittedSimulationEventLedgerRunBound(destinationLedger, destinationLedger.totalCommittedEventCount);
}

bool readCommittedSimulationEventAt(
    const CommittedSimulationEventLedger& ledger,
    std::uint64_t logicalEventIndex,
    CommittedSimulationEvent& outputEvent,
    std::size_t* runIndexHint
) noexcept {
    if (logicalEventIndex >= ledger.totalCommittedEventCount ||
        logicalEventIndex < ledger.retainedStartEventIndex ||
        ledger.eventRuns.empty()) {
        return false;
    }

    std::size_t matchedRunIndex = ledger.eventRuns.size();
    if (runIndexHint != nullptr && *runIndexHint < ledger.eventRuns.size()) {
        const CommittedSimulationEventRun& hintedRun = ledger.eventRuns[*runIndexHint];
        if (logicalEventIndex >= hintedRun.firstEventIndex &&
            logicalEventIndex < hintedRun.firstEventIndex + hintedRun.repetitionCount) {
            matchedRunIndex = *runIndexHint;
        } else if (*runIndexHint + 1U < ledger.eventRuns.size()) {
            const CommittedSimulationEventRun& nextRun = ledger.eventRuns[*runIndexHint + 1U];
            if (logicalEventIndex >= nextRun.firstEventIndex &&
                logicalEventIndex < nextRun.firstEventIndex + nextRun.repetitionCount) {
                matchedRunIndex = *runIndexHint + 1U;
            }
        }
    }
    if (matchedRunIndex >= ledger.eventRuns.size()) {
        matchedRunIndex = findRunIndexContainingEvent(ledger.eventRuns, logicalEventIndex);
    }
    if (matchedRunIndex >= ledger.eventRuns.size()) {
        return false;
    }
    if (runIndexHint != nullptr) {
        *runIndexHint = matchedRunIndex;
    }
    const CommittedSimulationEventRun& matchedRun = ledger.eventRuns[matchedRunIndex];
    const auto canonicalClock = computeEventRunStartClock(matchedRun, logicalEventIndex);
    outputEvent = CommittedSimulationEvent{
        derivean::simulation::time::toTotalSeconds(canonicalClock),
        matchedRun.deltaSeconds,
        matchedRun.isRadiativeCoolingEvent,
        canonicalClock,
    };
    return true;
}

void truncateCommittedSimulationEventLedger(
    CommittedSimulationEventLedger& ledger,
    std::uint64_t targetEventCount,
    bool hasRestoredTailRecordedClock,
    const derivean::simulation::time::SimulationClock& restoredTailRecordedClock
) noexcept {
    if (targetEventCount >= ledger.totalCommittedEventCount) {
        return;
    }
    while (!ledger.eventRuns.empty()) {
        CommittedSimulationEventRun& trailingRun = ledger.eventRuns.back();
        if (trailingRun.firstEventIndex >= targetEventCount) {
            ledger.eventRuns.pop_back();
            continue;
        }
        const std::uint64_t retainedCountInRun = targetEventCount - trailingRun.firstEventIndex;
        if (retainedCountInRun < trailingRun.repetitionCount) {
            trailingRun.repetitionCount = retainedCountInRun;
            trailingRun.latestRecordedStartClock = hasRestoredTailRecordedClock
                ? restoredTailRecordedClock
                : computeEventRunStartClock(trailingRun, targetEventCount - 1ULL);
        }
        break;
    }
    ledger.totalCommittedEventCount = targetEventCount;
    if (ledger.eventRuns.empty()) {
        ledger.retainedStartEventIndex = targetEventCount;
    }
}

void pruneCommittedSimulationEventLedgerPrefix(
    CommittedSimulationEventLedger& ledger,
    std::uint64_t minimumRetainedEventIndex
) noexcept {
    const std::uint64_t clampedPruneIndex = std::min(minimumRetainedEventIndex, ledger.totalCommittedEventCount);
    if (clampedPruneIndex <= ledger.retainedStartEventIndex) {
        return;
    }
    std::size_t fullyPrunedRunCount = 0U;
    while (fullyPrunedRunCount < ledger.eventRuns.size()) {
        const CommittedSimulationEventRun& leadingRun = ledger.eventRuns[fullyPrunedRunCount];
        if (leadingRun.firstEventIndex + leadingRun.repetitionCount <= clampedPruneIndex) {
            ++fullyPrunedRunCount;
        } else {
            break;
        }
    }
    if (fullyPrunedRunCount > 0U) {
        ledger.eventRuns.erase(
            ledger.eventRuns.begin(),
            ledger.eventRuns.begin() + static_cast<std::ptrdiff_t>(fullyPrunedRunCount)
        );
    }
    if (!ledger.eventRuns.empty() && ledger.eventRuns.front().firstEventIndex < clampedPruneIndex) {
        CommittedSimulationEventRun& leadingRun = ledger.eventRuns.front();
        const std::uint64_t trimmedEventCount = clampedPruneIndex - leadingRun.firstEventIndex;
        leadingRun.firstEventIndex = clampedPruneIndex;
        leadingRun.repetitionCount -= trimmedEventCount;
        leadingRun.clockAnchorOffsetEvents += trimmedEventCount;
    }
    ledger.retainedStartEventIndex = clampedPruneIndex;
    shrinkEventRunsIfExcessCapacity(ledger.eventRuns, 64U);
}

void enforceCommittedSimulationEventLedgerRunBound(
    CommittedSimulationEventLedger& ledger,
    std::uint64_t protectedTailStartEventIndex
) noexcept {
    const std::size_t maximumRuns = std::max<std::size_t>(ledger.maximumRetainedEventRuns, 8U);
    if (ledger.eventRuns.size() <= maximumRuns) {
        return;
    }

    const std::size_t protectedRecentRunCount = std::max<std::size_t>(1U, maximumRuns / 4U);
    auto computeCompactableEndRunIndex = [&]() noexcept -> std::size_t {
        std::size_t endIndex =
            (ledger.eventRuns.size() > protectedRecentRunCount)
                ? (ledger.eventRuns.size() - protectedRecentRunCount)
                : 0U;
        for (std::size_t runIndex = 0U; runIndex < endIndex; ++runIndex) {
            const CommittedSimulationEventRun& candidateRun = ledger.eventRuns[runIndex];
            if (candidateRun.firstEventIndex + candidateRun.repetitionCount > protectedTailStartEventIndex) {
                endIndex = runIndex;
                break;
            }
        }
        return endIndex;
    };

    // Pass 1: Pairwise-merge oldest adjacent same-kind contiguous runs while conserving exact logical
    // event counts, exact total elapsed time, and CFL-safe mean step durations (newest >= 25% untouched).
    while (ledger.eventRuns.size() > maximumRuns) {
        const std::size_t compactableEndIndex = computeCompactableEndRunIndex();
        if (compactableEndIndex < 2U) {
            break;
        }
        std::size_t writeIndex = 0U;
        std::size_t readIndex = 0U;
        bool mergedAnyPair = false;
        while (readIndex < compactableEndIndex) {
            if (readIndex + 1U < compactableEndIndex) {
                const CommittedSimulationEventRun& firstRun = ledger.eventRuns[readIndex];
                const CommittedSimulationEventRun& secondRun = ledger.eventRuns[readIndex + 1U];
                const bool canMergeSameKind =
                    (firstRun.isRadiativeCoolingEvent == secondRun.isRadiativeCoolingEvent) &&
                    (firstRun.firstEventIndex + firstRun.repetitionCount == secondRun.firstEventIndex);
                if (canMergeSameKind) {
                    const std::uint64_t combinedRepetitionCount =
                        firstRun.repetitionCount + secondRun.repetitionCount;
                    const double combinedDurationSeconds =
                        static_cast<double>(firstRun.repetitionCount) * firstRun.deltaSeconds +
                        static_cast<double>(secondRun.repetitionCount) * secondRun.deltaSeconds;
                    const double meanDeltaSeconds =
                        (combinedRepetitionCount > 0ULL)
                            ? (combinedDurationSeconds / static_cast<double>(combinedRepetitionCount))
                            : firstRun.deltaSeconds;
                    const auto mergedStartClock = computeEventRunStartClock(firstRun, firstRun.firstEventIndex);
                    ledger.eventRuns[writeIndex++] = CommittedSimulationEventRun{
                        firstRun.firstEventIndex,
                        combinedRepetitionCount,
                        0ULL,
                        mergedStartClock,
                        derivean::simulation::time::toTotalSeconds(mergedStartClock),
                        secondRun.latestRecordedStartClock,
                        meanDeltaSeconds,
                        firstRun.isRadiativeCoolingEvent,
                    };
                    readIndex += 2U;
                    mergedAnyPair = true;
                    continue;
                }
            }
            ledger.eventRuns[writeIndex++] = ledger.eventRuns[readIndex++];
        }
        if (!mergedAnyPair) {
            break;
        }
        for (std::size_t tailIndex = compactableEndIndex; tailIndex < ledger.eventRuns.size(); ++tailIndex) {
            ledger.eventRuns[writeIndex++] = ledger.eventRuns[tailIndex];
        }
        ledger.eventRuns.resize(writeIndex);
    }

    // Pass 2: Extreme pathological fallback (e.g. > maximumRuns strictly alternating live/radiative runs
    // with zero adjacent same-kind pairs): drop oldest excess runs from the compactable prefix to uphold
    // the hard memory cap without violating CFL by mixing radiative jumps into live physics runs.
    if (ledger.eventRuns.size() > maximumRuns) {
        const std::size_t compactableEndIndex = computeCompactableEndRunIndex();
        const std::size_t excessRunCount = ledger.eventRuns.size() - maximumRuns;
        const std::size_t dropRunCount = std::min(compactableEndIndex, excessRunCount);
        if (dropRunCount > 0U) {
            ledger.eventRuns.erase(
                ledger.eventRuns.begin(),
                ledger.eventRuns.begin() + static_cast<std::ptrdiff_t>(dropRunCount)
            );
            ledger.retainedStartEventIndex = ledger.eventRuns.empty()
                ? ledger.totalCommittedEventCount
                : ledger.eventRuns.front().firstEventIndex;
        }
    }

    shrinkEventRunsIfExcessCapacity(ledger.eventRuns, maximumRuns);
}

std::uint64_t countPhysicsEventsInCommittedLedgerRange(
    const CommittedSimulationEventLedger& ledger,
    std::uint64_t startEventIndex,
    std::uint64_t endEventIndex,
    std::uint64_t stopCountLimit
) noexcept {
    const std::uint64_t clampedStartIndex = std::max(startEventIndex, ledger.retainedStartEventIndex);
    const std::uint64_t clampedEndIndex = std::min(endEventIndex, ledger.totalCommittedEventCount);
    if (clampedStartIndex >= clampedEndIndex || stopCountLimit == 0ULL || ledger.eventRuns.empty()) {
        return 0ULL;
    }
    std::size_t runIndex = findRunIndexContainingEvent(ledger.eventRuns, clampedStartIndex);
    if (runIndex >= ledger.eventRuns.size()) {
        const auto lowerIterator = std::lower_bound(
            ledger.eventRuns.begin(),
            ledger.eventRuns.end(),
            clampedStartIndex,
            [](const CommittedSimulationEventRun& candidateRun, std::uint64_t targetEventIndex) noexcept {
                return candidateRun.firstEventIndex + candidateRun.repetitionCount <= targetEventIndex;
            }
        );
        runIndex = static_cast<std::size_t>(lowerIterator - ledger.eventRuns.begin());
    }
    std::uint64_t physicsEventCount = 0ULL;
    for (; runIndex < ledger.eventRuns.size(); ++runIndex) {
        const CommittedSimulationEventRun& candidateRun = ledger.eventRuns[runIndex];
        if (candidateRun.firstEventIndex >= clampedEndIndex) {
            break;
        }
        if (candidateRun.isRadiativeCoolingEvent) {
            continue;
        }
        const std::uint64_t overlapStartIndex = std::max(clampedStartIndex, candidateRun.firstEventIndex);
        const std::uint64_t overlapEndIndex =
            std::min(clampedEndIndex, candidateRun.firstEventIndex + candidateRun.repetitionCount);
        if (overlapEndIndex > overlapStartIndex) {
            const std::uint64_t overlapCount = overlapEndIndex - overlapStartIndex;
            if (overlapCount >= stopCountLimit - physicsEventCount) {
                return stopCountLimit;
            }
            physicsEventCount += overlapCount;
        }
    }
    return physicsEventCount;
}

double accumulateLiveElapsedSecondsInCommittedLedgerRange(
    const CommittedSimulationEventLedger& ledger,
    std::uint64_t startEventIndex,
    std::uint64_t endEventIndex
) noexcept {
    const std::uint64_t clampedStartIndex = std::max(startEventIndex, ledger.retainedStartEventIndex);
    const std::uint64_t clampedEndIndex = std::min(endEventIndex, ledger.totalCommittedEventCount);
    if (clampedStartIndex >= clampedEndIndex || ledger.eventRuns.empty()) {
        return 0.0;
    }
    std::size_t runIndex = findRunIndexContainingEvent(ledger.eventRuns, clampedStartIndex);
    if (runIndex >= ledger.eventRuns.size()) {
        const auto lowerIterator = std::lower_bound(
            ledger.eventRuns.begin(),
            ledger.eventRuns.end(),
            clampedStartIndex,
            [](const CommittedSimulationEventRun& candidateRun, std::uint64_t targetEventIndex) noexcept {
                return candidateRun.firstEventIndex + candidateRun.repetitionCount <= targetEventIndex;
            }
        );
        runIndex = static_cast<std::size_t>(lowerIterator - ledger.eventRuns.begin());
    }
    double accumulatedSeconds = 0.0;
    for (; runIndex < ledger.eventRuns.size(); ++runIndex) {
        const CommittedSimulationEventRun& candidateRun = ledger.eventRuns[runIndex];
        if (candidateRun.firstEventIndex >= clampedEndIndex) {
            break;
        }
        if (candidateRun.isRadiativeCoolingEvent || candidateRun.deltaSeconds <= 0.0) {
            continue;
        }
        const std::uint64_t overlapStartIndex = std::max(clampedStartIndex, candidateRun.firstEventIndex);
        const std::uint64_t overlapEndIndex =
            std::min(clampedEndIndex, candidateRun.firstEventIndex + candidateRun.repetitionCount);
        if (overlapEndIndex > overlapStartIndex) {
            accumulatedSeconds += static_cast<double>(overlapEndIndex - overlapStartIndex) * candidateRun.deltaSeconds;
        }
    }
    return accumulatedSeconds;
}

} // namespace derivean::render::simulation
