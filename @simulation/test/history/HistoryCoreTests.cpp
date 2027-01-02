#include "SimulationTestSupport.hpp"
#include "history/HistoryArenaAndLedgerTests.hpp"

#include "chronology/constant/JulianTime.hpp"
#include "planet-evolution/fn/AdvancePlanetColumns.hpp"
#include "planet-evolution/fn/InitializePlanetEvolution.hpp"

#include <atomic>
#include <cstddef>
#include <cstdint>
#include <thread>
#include <utility>

namespace derivean::simulation::test {
namespace {

void checkColumnPlanetHistoryCommitAndRollback(int& failures) {
    planetColumns::PlanetParameters parameters{};
    parameters.seed = 42U;
    parameters.subdivisionLevel = 2U;
    auto initialized = planetEvolution::initializePlanetColumns(parameters);
    requireSimulationCondition(failures, initialized.has_value(), "L=2 column planet initializes for history check");
    if (!initialized) {
        return;
    }

    const time::PhysicalInterval oneMillionYears{
        .beginSeconds = time::ExactSeconds{0},
        .durationSeconds = time::ExactSeconds{static_cast<std::int64_t>(1.0e6 * chronology::secondsPerJulianYear)},
    };
    history::CausalHistoryLedger ledger;
    planetEvolution::PlanetStepInputs inputs{};
    inputs.historyLedger = &ledger;
    inputs.historyRunIdentifier = 7U;
    inputs.historyPublishSequence = 1U;

    const auto rejectedWithoutCandidate = planetEvolution::advancePlanetColumns(*initialized, oneMillionYears, inputs);
    requireSimulationCondition(failures, !rejectedWithoutCandidate.has_value() && ledger.publishedEventCount() == 0U,
                               "advancePlanetColumns rejects a closed history ledger without ghost events");

    ledger.beginCandidate();
    const auto committed = planetEvolution::advancePlanetColumns(*initialized, oneMillionYears, inputs);
    const std::size_t expectedEvents =
        1U + (committed && committed->fracture.newlyFracturedEdgeCount > 0U ? 1U : 0U) +
        (committed && committed->tectonics.subductedBasaltRecycledKilograms > 0.0 ? 1U : 0U) +
        (committed && committed->impacts.incomingBolideCount > 0U ? 1U : 0U) +
        (committed && committed->impacts.solidCrustImpactCount > 0U ? 1U : 0U);
    requireSimulationCondition(
        failures, committed.has_value() && ledger.totalEventCount() == expectedEvents,
        "advancePlanetColumns stages IntervalCommit (and FissureFormation if fractured) in active candidate");
    ledger.rollbackCandidate();
    requireSimulationCondition(failures, ledger.totalEventCount() == 0U && ledger.publishedEventCount() == 0U,
                               "Rolling back a staged planet step leaves zero ghost history events");

    ledger.beginCandidate();
    const auto secondCommitted = planetEvolution::advancePlanetColumns(*initialized, oneMillionYears, inputs);
    ledger.commitCandidate();
    requireSimulationCondition(failures, secondCommitted.has_value() && ledger.publishedEventCount() == expectedEvents,
                               "Committing a staged planet step publishes exact IntervalCommit and fracture events");
}

void checkPagedHistoryCopyOnWriteConcurrentSafety(int& failures) {
    using namespace derivean::simulation::history;

    struct CopyOnWriteSampleRecord {
        std::uint64_t sequenceNumber = 0U;
        double quantity = 0.0;
        bool operator==(const CopyOnWriteSampleRecord&) const = default;
    };

    constexpr std::size_t recordsPerPage = 16U;
    constexpr std::size_t sealedRecordCount = recordsPerPage * 4U;
    constexpr std::size_t initialRecordCount = sealedRecordCount + 4U;

    PagedHistoryChannel<CopyOnWriteSampleRecord, recordsPerPage> liveChannel;
    for (std::size_t recordIndex = 0U; recordIndex < initialRecordCount; ++recordIndex) {
        const auto appended = liveChannel.append(CopyOnWriteSampleRecord{
            .sequenceNumber = static_cast<std::uint64_t>(recordIndex) + 100U,
            .quantity = static_cast<double>(recordIndex) * 1.25,
        });
        requireSimulationCondition(failures, appended.has_value(), "Copy-on-write safety seed append succeeds");
    }

    const auto baselineSnapshot = liveChannel;
    std::atomic<std::size_t> readerMismatchCount{0U};

    constexpr std::size_t iterationCount = 64U;
    for (std::size_t iterationIndex = 0U; iterationIndex < iterationCount; ++iterationIndex) {
        auto transientSnapshot = liveChannel;
        const std::uint64_t expectedBaseValue = liveChannel[0U].sequenceNumber;

        std::thread readerThread(
            [snapshot = std::move(transientSnapshot), expectedBaseValue, &readerMismatchCount]() noexcept {
                for (std::size_t passIndex = 0U; passIndex < 8U; ++passIndex) {
                    for (std::size_t recordIndex = 0U; recordIndex < sealedRecordCount; ++recordIndex) {
                        const auto& record = snapshot[recordIndex];
                        const std::uint64_t expectedSequence =
                            (recordIndex == 0U) ? expectedBaseValue : (static_cast<std::uint64_t>(recordIndex) + 100U);
                        if (record.sequenceNumber != expectedSequence) {
                            readerMismatchCount.fetch_add(1U, std::memory_order_relaxed);
                        }
                    }
                }
            });

        // Concurrently detach sealed page 0 for write while readerThread reads and drops its shared_ptr owner.
        const std::uint64_t iterationNumber = static_cast<std::uint64_t>(iterationIndex);
        liveChannel[0U].sequenceNumber = 10'000U + iterationNumber;
        liveChannel.beginCandidate();
        for (std::size_t tailIndex = 0U; tailIndex < recordsPerPage; ++tailIndex) {
            const auto candidateAppended = liveChannel.append(CopyOnWriteSampleRecord{
                .sequenceNumber = 50'000U + iterationNumber * 100U + static_cast<std::uint64_t>(tailIndex),
                .quantity = -2.0,
            });
            if (!candidateAppended.has_value()) {
                readerMismatchCount.fetch_add(1U, std::memory_order_relaxed);
            }
        }
        liveChannel.rollbackCandidate();
        readerThread.join();

        // After readerThread released its shared_ptr, truncate and re-append to exercise sole-owner acquire fence.
        auto soleOwnerChannel = liveChannel;
        soleOwnerChannel.clear();
        const std::uint64_t reappendedSequence = 90'000U + iterationNumber;
        const auto reappended = soleOwnerChannel.append(CopyOnWriteSampleRecord{
            .sequenceNumber = reappendedSequence,
            .quantity = 4.5,
        });
        if (!reappended || soleOwnerChannel[0U].sequenceNumber != reappendedSequence) {
            readerMismatchCount.fetch_add(1U, std::memory_order_relaxed);
        }
    }

    bool baselineIntact = baselineSnapshot.size() == initialRecordCount;
    for (std::size_t recordIndex = 0U; recordIndex < initialRecordCount && baselineIntact; ++recordIndex) {
        const auto& record = baselineSnapshot[recordIndex];
        if (record.sequenceNumber != static_cast<std::uint64_t>(recordIndex) + 100U ||
            record.quantity != static_cast<double>(recordIndex) * 1.25) {
            baselineIntact = false;
        }
        if (isAddressSanitizerActive() && isMemoryAddressPoisoned(&record)) {
            baselineIntact = false;
        }
    }

    requireSimulationCondition(
        failures, readerMismatchCount.load(std::memory_order_relaxed) == 0U && baselineIntact,
        "PagedHistoryPageDirectory copy-on-write snapshots remain race-free and intact across concurrent read, detach, "
        "and truncate");
}

} // namespace

int runHistoryCoreTests() {
    int failures = 0;
    checkPagedHistoryChannelAndCausalLedger(failures);
    checkColumnPlanetHistoryCommitAndRollback(failures);
    checkPagedHistoryCopyOnWriteConcurrentSafety(failures);
    return failures;
}

} // namespace derivean::simulation::test
