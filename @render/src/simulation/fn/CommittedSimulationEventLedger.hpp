#pragma once

#include "simulation/type/CommittedSimulationEvent.hpp"
#include "simulation/type/CommittedSimulationEventLedger.hpp"
#include "time/type/SimulationClock.hpp"

#include <cstddef>
#include <cstdint>

namespace derivean::render::simulation {

// Reconstructs the canonical split-clock instant for logicalEventIndex within eventRun using
// error-free TwoProd (Dekker 1971 / FMA) + TwoSum (Knuth 1997) so prefix trimming is bit-invariant.
derivean::simulation::time::SimulationClock computeEventRunStartClock(
    const CommittedSimulationEventRun& eventRun,
    std::uint64_t logicalEventIndex
) noexcept;

// Returns the logical count of committed events recorded on ledger since the last reset/warp.
std::uint64_t computeCommittedSimulationEventCount(
    const CommittedSimulationEventLedger& ledger
) noexcept;

// Returns allocated heap bytes retained by ledger (including unused vector capacity slack).
std::size_t computeCommittedSimulationEventLedgerBytes(
    const CommittedSimulationEventLedger& ledger
) noexcept;

// Clears all retained runs and resets logical counts, optionally releasing vector capacity.
void clearCommittedSimulationEventLedger(
    CommittedSimulationEventLedger& ledger,
    bool releaseAllocatedCapacity = true
) noexcept;

// Appends a single committed simulation event, coalescing into the trailing run when event kind,
// step duration, and split-clock continuity match. Returns the canonical committed event whose
// startElapsedClock is bit-identical between live execution and replay (#137).
CommittedSimulationEvent appendCommittedSimulationEvent(
    CommittedSimulationEventLedger& ledger,
    const CommittedSimulationEvent& event
);

// Appends repetitionCount consecutive identical-delta events starting at firstEvent as one run.
void appendCommittedSimulationEventRun(
    CommittedSimulationEventLedger& ledger,
    const CommittedSimulationEvent& firstEvent,
    std::uint64_t repetitionCount
);

// Appends the logical slice [sourceStartEventIndex, sourceEndEventIndex) from sourceLedger into
// destinationLedger without expanding runs, preserving exact split-clock anchors (#113, #137).
void appendCommittedSimulationEventLedgerSlice(
    CommittedSimulationEventLedger& destinationLedger,
    const CommittedSimulationEventLedger& sourceLedger,
    std::uint64_t sourceStartEventIndex,
    std::uint64_t sourceEndEventIndex
);

// Reads the committed event at logicalEventIndex into outputEvent (O(1) with sequential hint,
// O(log R) otherwise). Returns false if logicalEventIndex is outside the retained range.
bool readCommittedSimulationEventAt(
    const CommittedSimulationEventLedger& ledger,
    std::uint64_t logicalEventIndex,
    CommittedSimulationEvent& outputEvent,
    std::size_t* runIndexHint = nullptr
) noexcept;

// Truncates the tail of ledger back to targetEventCount (used by atomic frame submission rollback).
void truncateCommittedSimulationEventLedger(
    CommittedSimulationEventLedger& ledger,
    std::uint64_t targetEventCount,
    bool hasRestoredTailRecordedClock = false,
    const derivean::simulation::time::SimulationClock& restoredTailRecordedClock = {}
) noexcept;

// Losslessly prunes all events strictly older than minimumRetainedEventIndex while preserving exact
// logical indices and split-clock anchors for all surviving events.
void pruneCommittedSimulationEventLedgerPrefix(
    CommittedSimulationEventLedger& ledger,
    std::uint64_t minimumRetainedEventIndex
) noexcept;

// Enforces ledger.maximumRetainedEventRuns by pairwise-merging oldest adjacent same-kind runs while
// conserving total event count and elapsed time, protecting recent history and any uncommitted tail.
void enforceCommittedSimulationEventLedgerRunBound(
    CommittedSimulationEventLedger& ledger,
    std::uint64_t protectedTailStartEventIndex
) noexcept;

// Counts non-radiative physics events in [startEventIndex, endEventIndex), stopping early once
// stopCountLimit is reached (O(log R) start lookup + O(runs touched), #130).
std::uint64_t countPhysicsEventsInCommittedLedgerRange(
    const CommittedSimulationEventLedger& ledger,
    std::uint64_t startEventIndex,
    std::uint64_t endEventIndex,
    std::uint64_t stopCountLimit
) noexcept;

// Sums positive live (non-radiative) deltaSeconds in [startEventIndex, endEventIndex) in O(R).
double accumulateLiveElapsedSecondsInCommittedLedgerRange(
    const CommittedSimulationEventLedger& ledger,
    std::uint64_t startEventIndex,
    std::uint64_t endEventIndex
) noexcept;

} // namespace derivean::render::simulation
