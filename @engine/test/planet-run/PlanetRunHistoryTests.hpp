// Cohesive engine planet-run history test suite (~395 lines): verifies atomic HistoryView publication,
// clock-mode transition logging, O(1) candidate rollback with zero ghosts, snapshot non-pinning,
// restart isolation, H08 encapsulated view immutability across rollback/commit/page-boundary, and FORWARD_REF
// rejection.
#pragma once

#include "planet-run/service/PlanetRun.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"

#include <atomic>
#include <chrono>
#include <cstdio>
#include <memory>
#include <stop_token>
#include <string>
#include <thread>
#include <utility>

namespace derivean::engine::test {
namespace {

struct CandidateRollbackSnapshot {
    std::uint64_t runIdentity = 0U;
    planetRun::PlanetSampleStore::View sample{};
    std::optional<planetInterval::CommittedInterval> lastInterval{};
};

struct CandidateRollbackControl {
    std::atomic<bool> failNextAdvance{false};
    std::atomic<bool> waitForCancellation{false};
    std::atomic<bool> workerEnteredCancellableAdvance{false};
    std::atomic<const planetRun::PlanetRunHistory*> firstRunHistory{nullptr};
    world::MatterView sharedMatter{};
};

struct CandidateRollbackTestModel {
    using Snapshot = CandidateRollbackSnapshot;
    using Result = planetRun::BoundaryResult<Snapshot>;

    std::shared_ptr<CandidateRollbackControl> control{};

    Result initialize(planetRun::Configuration configuration, std::uint64_t runIdentity, std::stop_token,
                      core::WorkQueue&) const {
        const auto boundary = simulation::time::deepTimeBoundary(0U, configuration.stepCount).value();
        auto matter = control->sharedMatter;
        auto sample = std::make_shared<const planetRun::PlanetSampleStore::Sample>(
            planetRun::PlanetSampleStore::Sample{std::move(matter), boundary, {}});
        return std::make_shared<Snapshot>(Snapshot{.runIdentity = runIdentity, .sample = std::move(sample)});
    }

    Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared, core::WorkQueue&,
                   std::stop_token cancellation, planetRun::PlanetRunHistory* runHistory = nullptr,
                   std::uint64_t nextPublishSequence = 0U) const {
        if (runHistory != nullptr) {
            const planetRun::PlanetRunHistory* expectedNull = nullptr;
            control->firstRunHistory.compare_exchange_strong(expectedNull, runHistory, std::memory_order_acq_rel);
            static_cast<void>(runHistory->ledger.recordEvent(simulation::history::HistoryEventRecord{
                .domainKind = simulation::history::HistoryDomainKind::CrustalImpacts,
                .eventKind = simulation::history::HistoryEventKind::BolideEntry,
                .position =
                    simulation::history::HistoryPosition{
                        .runIdentifier = base.runIdentity,
                        .publishSequence = nextPublishSequence,
                        .exactTimeSeconds = prepared.after.elapsedSeconds,
                        .clockModeIdentifier = static_cast<std::uint32_t>(prepared.after.mode),
                        .rootIntervalIndex = prepared.after.step,
                    },
                .primaryQuantity = 1.0e10,
            }));
        }
        if (control->waitForCancellation.load(std::memory_order_acquire)) {
            control->workerEnteredCancellableAdvance.store(true, std::memory_order_release);
            while (!cancellation.stop_requested()) {
                std::this_thread::sleep_for(std::chrono::milliseconds(1));
            }
            return std::unexpected("Candidate cancelled by restart");
        }
        if (control->failNextAdvance.load(std::memory_order_acquire)) {
            return std::unexpected("Injected candidate failure");
        }
        auto nextFields = std::make_shared<world::MaterialFields>(*base.sample->matter->fields);
        nextFields->revision = base.sample->matter->fields->revision + 1U;
        auto nextMatter = std::make_shared<const world::MatterSnapshot>(
            world::MatterSnapshot{std::move(nextFields), base.sample->matter->grid, base.sample->matter->surfaceBvh,
                                  base.sample->matter->reference});
        auto nextSample = std::make_shared<const planetRun::PlanetSampleStore::Sample>(
            planetRun::PlanetSampleStore::Sample{std::move(nextMatter), prepared.after, {}});
        planetInterval::CommittedInterval interval{};
        interval.before =
            planetRun::Revision{base.runIdentity, base.sample->matter->fields->revision, base.sample->time};
        interval.after = planetRun::Revision{base.runIdentity, nextSample->matter->fields->revision, prepared.after};
        return std::make_shared<Snapshot>(Snapshot{
            .runIdentity = base.runIdentity,
            .sample = std::move(nextSample),
            .lastInterval = interval,
        });
    }
};

template <class Controller> [[nodiscard]] auto waitControllerPausedOrFailed(const Controller& controller) {
    for (int attempt = 0; attempt < 2000; ++attempt) {
        const auto status = controller.read();
        if (status.phase == planetRun::Phase::paused || status.phase == planetRun::Phase::failed) {
            return status;
        }
        std::this_thread::sleep_for(std::chrono::milliseconds(5));
    }
    return controller.read();
}

} // namespace

[[nodiscard]] inline bool checkPlanetRunHistoryViewRollbackAndRestartIsolation() {
    using namespace simulation::history;

    bool ok = true;
    planetRun::PlanetRun run;
    planetRun::Configuration configuration{};
    configuration.seed = 42U;
    configuration.surfaceRefinements = 3U;
    configuration.stepCount = 4U;
    configuration.targetStep = 0U;
    configuration.mixingAmplitude = 0.05;

    if (!run.start(configuration).has_value()) {
        return false;
    }
    const auto initialStatus = waitControllerPausedOrFailed(run);
    if (initialStatus.phase != planetRun::Phase::paused || !initialStatus.snapshot || !initialStatus.history.valid()) {
        return false;
    }
    const world::MatterView reusableTestMatter = initialStatus.snapshot->sample->matter;
    ok &= initialStatus.history.runIdentifier() == initialStatus.runIdentity &&
          initialStatus.history.publishSequence() == 1U && initialStatus.history.publishedIntervalCount() == 0U;

    // 1. Deep Time step 1 publishes interval + IntervalCommit (DeepTime mode) atomically alongside Snapshot.
    if (!run.advance(1U).has_value()) {
        return false;
    }
    const auto stepOne = waitControllerPausedOrFailed(run);
    ok &= stepOne.phase == planetRun::Phase::paused && stepOne.snapshot != nullptr && stepOne.history.valid() &&
          stepOne.history.publishSequence() == 2U && stepOne.history.publishedIntervalCount() == 1U;
    const auto* firstInterval = stepOne.history.tryIntervalAt(0U);
    ok &=
        firstInterval != nullptr && firstInterval->after.revision == stepOne.snapshot->sample->matter->fields->revision;

    bool sawDeepTimeIntervalCommit = false;
    bool allCraterEventsHaveBolideCause = true;
    for (std::size_t index = 0U; index < stepOne.history.publishedEventCount(); ++index) {
        const HistoryEventRecord* event = stepOne.history.tryEventAt(index);
        if (event == nullptr) {
            ok = false;
            continue;
        }
        if (event->eventKind == HistoryEventKind::IntervalCommit &&
            event->position.clockModeIdentifier == static_cast<std::uint32_t>(simulation::time::TimeMode::DeepTime)) {
            sawDeepTimeIntervalCommit = true;
        }
        if (event->eventKind == HistoryEventKind::CraterFormation) {
            const HistoryEventRecord* causeEvent = stepOne.history.findEventByIdentifier(event->causeEventIdentifier);
            allCraterEventsHaveBolideCause &=
                causeEvent != nullptr && causeEvent->eventKind == HistoryEventKind::BolideEntry;
        }
    }
    ok &= sawDeepTimeIntervalCommit && allCraterEventsHaveBolideCause;

    // 2. Clock-mode transition DeepTime -> DayTime logs ClockModeTransition without adding a second interval/transfer.
    const std::uint64_t revisionBeforeDayTime = stepOne.snapshot->sample->matter->fields->revision;
    if (!run.enterDayTime().has_value()) {
        return false;
    }
    const auto dayStart = waitControllerPausedOrFailed(run);
    ok &= dayStart.phase == planetRun::Phase::paused && dayStart.snapshot != nullptr &&
          dayStart.snapshot->sample->matter->fields->revision == revisionBeforeDayTime &&
          dayStart.history.publishedIntervalCount() == 1U &&
          dayStart.history.publishedEventCount() == stepOne.history.publishedEventCount() + 1U;
    const auto* enterDayEvent = dayStart.history.tryEventAt(
        dayStart.history.publishedEventCount() > 0U ? dayStart.history.publishedEventCount() - 1U : 0U);
    ok &=
        enterDayEvent != nullptr && enterDayEvent->eventKind == HistoryEventKind::ClockModeTransition &&
        enterDayEvent->position.clockModeIdentifier == static_cast<std::uint32_t>(simulation::time::TimeMode::DayTime);

    // 3. Day Time advance records IntervalCommit with DayTime clockModeIdentifier.
    if (!run.advanceDayTime(simulation::time::ExactSeconds{3600}).has_value()) {
        return false;
    }
    const auto dayStepped = waitControllerPausedOrFailed(run);
    ok &= dayStepped.phase == planetRun::Phase::paused && dayStepped.history.publishedIntervalCount() == 2U;
    const auto* dayIntervalEvent = dayStepped.history.tryEventAt(
        dayStepped.history.publishedEventCount() > 0U ? dayStepped.history.publishedEventCount() - 1U : 0U);
    ok &= dayIntervalEvent != nullptr && dayIntervalEvent->eventKind == HistoryEventKind::IntervalCommit &&
          dayIntervalEvent->position.clockModeIdentifier ==
              static_cast<std::uint32_t>(simulation::time::TimeMode::DayTime);

    // 4. Return to Deep Time logs ClockModeTransition without extra interval.
    if (!run.returnToDeepTime().has_value()) {
        return false;
    }
    const auto returnedDeep = waitControllerPausedOrFailed(run);
    ok &= returnedDeep.phase == planetRun::Phase::paused && returnedDeep.history.publishedIntervalCount() == 2U;
    const auto* returnDeepEvent = returnedDeep.history.tryEventAt(
        returnedDeep.history.publishedEventCount() > 0U ? returnedDeep.history.publishedEventCount() - 1U : 0U);
    ok &= returnDeepEvent != nullptr && returnDeepEvent->eventKind == HistoryEventKind::ClockModeTransition &&
          returnDeepEvent->position.clockModeIdentifier ==
              static_cast<std::uint32_t>(simulation::time::TimeMode::DeepTime);

    // 5. Restart isolation + zero pinning of old Snapshots by HistoryView.
    const planetRun::HistoryView runOneHistoryView = returnedDeep.history;
    if (!run.start(configuration).has_value()) {
        return false;
    }
    const auto runTwoInitial = waitControllerPausedOrFailed(run);
    ok &= runTwoInitial.phase == planetRun::Phase::paused &&
          runTwoInitial.runIdentity == initialStatus.runIdentity + 1U &&
          runTwoInitial.history.runIdentifier() == runTwoInitial.runIdentity &&
          runTwoInitial.history.publishedIntervalCount() == 0U && runTwoInitial.history.publishedEventCount() == 0U &&
          !runTwoInitial.history.sharesRunHistoryOwnerWith(runOneHistoryView) &&
          runOneHistoryView.publishedIntervalCount() == 2U;

    // Explicit non-pinning & O(1) candidate rollback (failure + restart cancellation) via deterministic test model.
    auto control = std::make_shared<CandidateRollbackControl>();
    control->sharedMatter = reusableTestMatter;
    planetRun::RunController<CandidateRollbackTestModel> rollbackController(CandidateRollbackTestModel{control});
    if (!rollbackController.start(configuration).has_value()) {
        return false;
    }
    std::weak_ptr<const CandidateRollbackSnapshot> mockStepZeroWeak;
    {
        const auto mockInit = waitControllerPausedOrFailed(rollbackController);
        mockStepZeroWeak = mockInit.snapshot;
        ok &= mockInit.phase == planetRun::Phase::paused && mockInit.history.valid();
    }
    if (!rollbackController.advance(1U).has_value()) {
        return false;
    }
    planetRun::HistoryView retainedHistoryView{};
    const planetRun::PlanetRunHistory* observedRunOneHistory = nullptr;
    std::uint64_t committedNextIdentifier = 0U;
    {
        const auto mockStepOne = waitControllerPausedOrFailed(rollbackController);
        retainedHistoryView = mockStepOne.history;
        observedRunOneHistory = control->firstRunHistory.load(std::memory_order_acquire);
        committedNextIdentifier =
            observedRunOneHistory != nullptr ? observedRunOneHistory->ledger.nextEventIdentifier() : 0U;
        ok &= mockStepOne.phase == planetRun::Phase::paused && mockStepOne.history.publishedIntervalCount() == 1U &&
              mockStepOne.history.publishedEventCount() == 2U && mockStepZeroWeak.expired() &&
              observedRunOneHistory != nullptr;
    }

    // Trigger candidate failure after candidate event append: must roll back in O(1) with ZERO ghosts.
    control->failNextAdvance.store(true, std::memory_order_release);
    if (!rollbackController.advance(1U).has_value()) {
        return false;
    }
    const auto failedStatus = waitControllerPausedOrFailed(rollbackController);
    const bool failureRollbackZeroGhosts =
        failedStatus.phase == planetRun::Phase::failed && failedStatus.history.publishedEventCount() == 2U &&
        failedStatus.history.publishedIntervalCount() == 1U && observedRunOneHistory != nullptr &&
        observedRunOneHistory->ledger.totalEventCount() == 2U && observedRunOneHistory->intervals.size() == 1U &&
        observedRunOneHistory->ledger.nextEventIdentifier() == committedNextIdentifier;
    ok &= failureRollbackZeroGhosts;

    // Trigger cancellation-by-restart mid-candidate: old run history must roll back with ZERO ghosts; new run clean.
    control->failNextAdvance.store(false, std::memory_order_release);
    control->waitForCancellation.store(true, std::memory_order_release);
    if (!rollbackController.resume().has_value()) {
        return false;
    }
    for (int waitAttempt = 0;
         waitAttempt < 1000 && !control->workerEnteredCancellableAdvance.load(std::memory_order_acquire);
         ++waitAttempt) {
        std::this_thread::sleep_for(std::chrono::milliseconds(1));
    }
    control->waitForCancellation.store(false, std::memory_order_release);
    if (!rollbackController.start(configuration).has_value()) {
        return false;
    }
    const auto restartedMock = waitControllerPausedOrFailed(rollbackController);
    const bool cancelRollbackAndIsolationPassed =
        restartedMock.phase == planetRun::Phase::paused && restartedMock.runIdentity == failedStatus.runIdentity + 1U &&
        restartedMock.history.runIdentifier() == restartedMock.runIdentity &&
        restartedMock.history.publishedEventCount() == 0U && restartedMock.history.publishedIntervalCount() == 0U &&
        !restartedMock.history.sharesRunHistoryOwnerWith(retainedHistoryView) && observedRunOneHistory != nullptr &&
        observedRunOneHistory->ledger.totalEventCount() == 2U &&
        observedRunOneHistory->ledger.publishedEventCount() == 2U &&
        observedRunOneHistory->ledger.nextEventIdentifier() == committedNextIdentifier;
    ok &= cancelRollbackAndIsolationPassed;

    // 6. H08 encapsulated immutable HistoryView + FORWARD_REF rejection regression (Astra exact reproduction):
    //    hold oldView at count=1 across open candidate -> rollback -> new commit reusing ID -> page boundary ->
    //    oldView MUST still report exact 0 descendants, nullptr for reused ID, and 1 consumed event.
    bool encapsulatedViewImmutabilityPassed = false;
    bool forwardRefRejected = false;
    {
        auto isolatedHistory = std::make_shared<planetRun::PlanetRunHistory>();
        isolatedHistory->runIdentifier = 77U;

        const auto forwardRefAttempt = isolatedHistory->ledger.recordEvent(HistoryEventRecord{
            .causeEventIdentifier = 2U,
            .domainKind = HistoryDomainKind::CrustalImpacts,
            .eventKind = HistoryEventKind::CraterFormation,
            .position = HistoryPosition{.runIdentifier = 77U, .publishSequence = 1U},
        });
        const auto selfRefAttempt = isolatedHistory->ledger.recordEvent(HistoryEventRecord{
            .causeEventIdentifier = 1U,
            .domainKind = HistoryDomainKind::CrustalImpacts,
            .eventKind = HistoryEventKind::CraterFormation,
            .position = HistoryPosition{.runIdentifier = 77U, .publishSequence = 1U},
        });
        forwardRefRejected = !forwardRefAttempt.has_value() && !selfRefAttempt.has_value() &&
                             isolatedHistory->ledger.totalEventCount() == 0U &&
                             isolatedHistory->ledger.nextEventIdentifier() == 1U;

        const auto parentIdentifier = isolatedHistory->ledger.recordEvent(HistoryEventRecord{
            .domainKind = HistoryDomainKind::CrustalImpacts,
            .eventKind = HistoryEventKind::BolideEntry,
            .position = HistoryPosition{.runIdentifier = 77U, .publishSequence = 1U, .substepIndex = 1U},
        });
        const planetRun::HistoryView oldView = planetRun::makeHistoryView(isolatedHistory, 1U);

        // Open candidate and append a child crater with ID 2 -> must remain strictly invisible through oldView.
        isolatedHistory->beginCandidate();
        const auto candidateCraterIdentifier = isolatedHistory->ledger.recordEvent(HistoryEventRecord{
            .causeEventIdentifier = parentIdentifier.value_or(invalidHistoryEventIdentifier),
            .domainKind = HistoryDomainKind::CrustalImpacts,
            .eventKind = HistoryEventKind::CraterFormation,
            .position = HistoryPosition{.runIdentifier = 77U, .publishSequence = 2U, .substepIndex = 2U},
        });
        HistoryConsumerCursor candidateCursor{};
        const std::size_t candidateConsumedCount =
            oldView.consumeEvents(candidateCursor, [](std::size_t, const HistoryEventRecord&) noexcept {
            });
        const bool invisibleDuringOpenCandidate =
            parentIdentifier.has_value() && *parentIdentifier == 1U && candidateCraterIdentifier.has_value() &&
            *candidateCraterIdentifier == 2U && oldView.publishedEventCount() == 1U &&
            oldView.tryEventAt(1U) == nullptr && oldView.findEventByIdentifier(2U) == nullptr &&
            oldView.collectCausalDescendants(1U).empty() && candidateConsumedCount == 1U;

        // Rollback candidate, then commit a new child fissure reusing ID 2 across a fresh commit + page boundary.
        isolatedHistory->rollbackCandidate();
        isolatedHistory->beginCandidate();
        const auto committedFissureIdentifier = isolatedHistory->ledger.recordEvent(HistoryEventRecord{
            .causeEventIdentifier = *parentIdentifier,
            .domainKind = HistoryDomainKind::SeismicMechanics,
            .eventKind = HistoryEventKind::FissureFormation,
            .position = HistoryPosition{.runIdentifier = 77U, .publishSequence = 2U, .substepIndex = 3U},
        });
        isolatedHistory->commitCandidate();
        const planetRun::HistoryView newView = planetRun::makeHistoryView(isolatedHistory, 2U);

        // Cross a page boundary (> 4096 events) on a third commit while holding both oldView and newView.
        isolatedHistory->beginCandidate();
        for (std::size_t filler = 0U; filler < defaultPagedHistoryChannelRecordsPerPage + 8U; ++filler) {
            static_cast<void>(isolatedHistory->ledger.recordEvent(HistoryEventRecord{
                .causeEventIdentifier = *committedFissureIdentifier,
                .domainKind = HistoryDomainKind::SeismicMechanics,
                .eventKind = HistoryEventKind::RockfallTrigger,
                .position = HistoryPosition{.runIdentifier = 77U,
                                            .publishSequence = 3U,
                                            .substepIndex = static_cast<std::uint32_t>(filler + 4U)},
            }));
        }
        isolatedHistory->commitCandidate();

        HistoryConsumerCursor oldFreshCursor{};
        const std::size_t oldFreshConsumed =
            oldView.consumeEvents(oldFreshCursor, [](std::size_t, const HistoryEventRecord&) noexcept {
            });
        HistoryConsumerCursor newFreshCursor{};
        const std::size_t newFreshConsumed =
            newView.consumeEvents(newFreshCursor, [](std::size_t, const HistoryEventRecord&) noexcept {
            });

        const auto oldDescendants = oldView.collectCausalDescendants(1U);
        const auto newDescendants = newView.collectCausalDescendants(1U);
        const auto newAncestors = newView.collectCausalAncestors(2U);
        const auto* newEventTwo = newView.findEventByIdentifier(2U);
        encapsulatedViewImmutabilityPassed =
            invisibleDuringOpenCandidate && committedFissureIdentifier.has_value() &&
            *committedFissureIdentifier == 2U && oldView.publishedEventCount() == 1U &&
            oldView.tryEventAt(1U) == nullptr && oldView.findEventByIdentifier(2U) == nullptr &&
            oldDescendants.empty() && oldFreshConsumed == 1U && newView.publishedEventCount() == 2U &&
            newView.tryEventAt(2U) == nullptr && newEventTwo != nullptr &&
            newEventTwo->eventKind == HistoryEventKind::FissureFormation && newDescendants.size() == 1U &&
            newDescendants[0].eventIdentifier == 2U &&
            newDescendants[0].eventKind == HistoryEventKind::FissureFormation && newAncestors.size() == 1U &&
            newAncestors[0].eventIdentifier == 1U && newFreshConsumed == 2U;
    }
    ok &= forwardRefRejected && encapsulatedViewImmutabilityPassed;

    std::printf("  [4G-6j-b/6n planet-history] events=%zu intervals=%zu failRollbackZeroGhosts=%d "
                "cancelRollbackIsolated=%d unpinned=%d h08Immutable=%d forwardRefRejected=%d\n",
                runOneHistoryView.publishedEventCount(), runOneHistoryView.publishedIntervalCount(),
                failureRollbackZeroGhosts ? 1 : 0, cancelRollbackAndIsolationPassed ? 1 : 0,
                mockStepZeroWeak.expired() ? 1 : 0, encapsulatedViewImmutabilityPassed ? 1 : 0,
                forwardRefRejected ? 1 : 0);
    return ok;
}

} // namespace derivean::engine::test
