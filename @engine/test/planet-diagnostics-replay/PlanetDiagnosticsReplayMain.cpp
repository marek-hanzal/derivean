#include "CheckDiagnosticInventory.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "planet-restart/PlanetEvidence.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include <chrono>
#include <cstdio>
#include <ranges>
#include <sstream>

namespace derivean::engine::test::planetDiagnosticsReplay {
namespace {
using planetChecks::accept;
using planetChecks::checked;
using planetChecks::checkTime;
using planetChecks::ExactSeconds;
using planetChecks::settled;
using planetChecks::TimeMode;
using enum TimeMode;
using planetRun::Configuration;
using planetRun::PlanetModel;
using planetRun::PlanetRun;
using planetRun::Revision;
using planetRun::Status;

constexpr std::uint64_t deepIntervalCount = 16;
constexpr std::size_t initialOwnerCount = 800;
constexpr std::size_t refinedOwnerCount = 802;
constexpr Configuration configuration{.seed = 42, .surfaceRefinements = 1, .stepCount = deepIntervalCount};

struct RunEvidence {
    Status initial;
    Status first;
    Status fifth;
    Status finalDeep;
    Status firstDay;
    Status secondDay;
};

Status paused(const PlanetRun& run, planetRun::CommandResult command) {
    accept(std::move(command));
    return settled(run, planetRun::Phase::paused, std::chrono::seconds{60});
}

Revision revisionOf(const Status& status) {
    return {status.runIdentity, status.snapshot->sample->matter->fields->revision, status.snapshot->sample->time};
}

void checkBoundary(const Status& status, std::uint64_t step, TimeMode mode = DeepTime, unsigned ticks = 0) {
    const auto revision = revisionOf(status);
    checkTime(revision.time, step, deepIntervalCount, mode, ticks);
    require(status.runIdentity != 0 && status.snapshot->runIdentity == status.runIdentity &&
                revision.revision == step + ticks + 1 && status.snapshot->initialPointCount == initialOwnerCount &&
                status.snapshot->material.size() == (step == 0 ? initialOwnerCount : refinedOwnerCount),
            std::format("step {} day tick {} has wrong run identity, revision or material owner count", step, ticks));
}

void checkReceipt(const Status& status, std::uint64_t step, TimeMode mode = DeepTime, unsigned ticks = 0) {
    checkBoundary(status, step, mode, ticks);
    const auto& receipt = status.snapshot->lastInterval;
    const auto current = revisionOf(status);
    const bool repaired = mode == DeepTime && step == 1;
    const auto label = std::format("revision {} |", current.revision);
    require(receipt && receipt->after == current && receipt->before.runIdentity == status.runIdentity &&
                receipt->before.revision == current.revision - 1,
            label + " missing a receipt fenced to the last committed root interval and its run");
    checkTime(receipt->before.time, mode == DeepTime ? step - 1 : step, deepIntervalCount, mode,
              mode == DayTime ? ticks - 1 : 0);
    require(receipt->materialVolumesBefore == (repaired ? initialOwnerCount : refinedOwnerCount) &&
                receipt->materialVolumesAfter == refinedOwnerCount && receipt->counts.acceptedIntervals == 1 &&
                receipt->counts.spatialRepairs == (repaired ? 1u : 0u) &&
                receipt->counts.refinedParents == (repaired ? 2u : 0u),
            std::format("{} owners {} -> {}, accepted intervals {}, repairs {}, parents {}", label,
                        receipt->materialVolumesBefore, receipt->materialVolumesAfter,
                        receipt->counts.acceptedIntervals, receipt->counts.spatialRepairs,
                        receipt->counts.refinedParents));
    require(receipt->endpointBalance.has_value(), label + " missing the complete material endpoint comparison");
    require(receipt->gravitationalRemapAllowanceJoules.has_value() == repaired,
            label + " the S05 integration allowance must appear exactly when the material was remapped");
    if (!repaired) {
        compare(receipt->gravitationalPotentialEnergyChangeJoules, 0, label + " retained S05 estimate change in J");
        const auto& balance = *receipt->endpointBalance;
        require(std::ranges::all_of(balance.components,
                                    [](const auto& component) {
                                        return component.kilograms == 0;
                                    }) &&
                    balance.internalEnergyJoules == 0 && balance.resolvedKineticEnergyJoules == 0 &&
                    balance.linearMomentumKilogramMetersPerSecond == world::Vector3Double{} &&
                    balance.angularMomentumKilogramMetersSquaredPerSecond == world::Vector3Double{},
                label + " retained homogeneous material has a nonzero endpoint difference");
    }
}

void checkDayEntry(const Status& entered, const Status& finalDeep) {
    checkBoundary(entered, deepIntervalCount, DayTime);
    require(entered.snapshot->sample->matter == finalDeep.snapshot->sample->matter &&
                entered.snapshot->sample->time.elapsedSeconds == finalDeep.snapshot->sample->time.elapsedSeconds &&
                !entered.snapshot->lastInterval,
            "entering Day Time must preserve the physical boundary and drop the previous Deep Time receipt");
}

RunEvidence runScenario(bool observing) {
    const ExactSeconds dayDuration{1, 128};
    PlanetRun run;
    const auto started = std::chrono::steady_clock::now();
    RunEvidence evidence;
    evidence.initial = paused(run, run.start(configuration));
    if (observing) {
        readRepeatedly(*evidence.initial.snapshot);
    }
    accept(run.advance(1));
    if (observing) {
        const auto published = run.read().snapshot;
        readRepeatedly(*published);
    }
    evidence.first = settled(run, planetRun::Phase::paused, std::chrono::seconds{60});
    evidence.fifth = paused(run, run.runTo(5));
    if (observing) {
        readRepeatedly(*evidence.fifth.snapshot);
    }
    evidence.finalDeep = paused(run, run.runTo(deepIntervalCount));
    const auto dayEntry = paused(run, run.enterDayTime());
    evidence.firstDay = paused(run, run.advanceDayTime(dayDuration));
    if (observing) {
        readRepeatedly(*evidence.firstDay.snapshot);
    }
    evidence.secondDay = paused(run, run.advanceDayTime(dayDuration));
    const std::chrono::duration<double> elapsed = std::chrono::steady_clock::now() - started;
    std::printf("S09j production CPU path | %s wall=%.6f s\n",
                observing ? "128 inventory reads, ended before continuation" : "zero inventory reads", elapsed.count());

    checkBoundary(evidence.initial, 0);
    require(!evidence.initial.snapshot->lastInterval, "new run exposed a confirmed interval before its first advance");
    checkReceipt(evidence.first, 1);
    checkReceipt(evidence.fifth, 5);
    checkReceipt(evidence.finalDeep, deepIntervalCount);
    checkDayEntry(dayEntry, evidence.finalDeep);
    checkReceipt(evidence.firstDay, deepIntervalCount, DayTime, 1);
    checkReceipt(evidence.secondDay, deepIntervalCount, DayTime, 2);
    return evidence;
}

void comparePhysicalState(const Status& expected, const Status& actual, std::string_view boundary) {
    auto expectedConfiguration = expected.configuration;
    expectedConfiguration.targetStep = actual.configuration.targetStep;
    require(expectedConfiguration == actual.configuration, std::format("{} physical configuration changed", boundary));
    std::stringstream storage{std::ios::in | std::ios::out | std::ios::binary};
    const auto visit = [&](const Status& status, bool record) {
        planetRestart::FieldEvidence evidence{storage, std::string(boundary), record};
        planetRestart::observePlanet(evidence, *status.snapshot);
        evidence.finish();
    };
    visit(expected, true);
    visit(actual, false);
}

Status restore(const Status& saved) {
    const auto bytes = checked(planetRestoration::encode(saved));
    auto restored = checked(planetRestoration::decode(bytes, saved.runIdentity, 2));
    require(restored.phase == planetRun::Phase::paused && restored.snapshot &&
                restored.runIdentity != saved.runIdentity && restored.origin == revisionOf(saved) &&
                restored.snapshot->runIdentity == restored.runIdentity && !restored.snapshot->lastInterval,
            "restoration must publish its exact saved boundary under a new identity without the old receipt");
    return restored;
}

void advanceRestored(Status& status, WorkQueue& workers, const std::optional<ExactSeconds>& day = std::nullopt,
                     bool entering = false) {
    PlanetModel model;
    status.snapshot = checked(planetRun::computeBoundary(model, workers, status, {}, day, entering));
    status.targetStep = status.snapshot->sample->time.step;
    status.configuration.targetStep = status.targetStep;
}

void checkRestoredContinuation(const RunEvidence& baseline, const RunEvidence& observed) {
    const ExactSeconds dayDuration{1, 128};
    WorkQueue workers{2};
    auto deep = restore(observed.fifth);
    comparePhysicalState(baseline.fifth, deep, "restored Deep Time k=5");
    readRepeatedly(*deep.snapshot);
    for (std::uint64_t step = 6; step <= deepIntervalCount; ++step) {
        advanceRestored(deep, workers);
        checkReceipt(deep, step);
    }
    comparePhysicalState(baseline.finalDeep, deep, "restored Deep Time continuation");
    const auto finalDeep = deep;
    advanceRestored(deep, workers, {}, true);
    checkDayEntry(deep, finalDeep);
    advanceRestored(deep, workers, dayDuration);
    checkReceipt(deep, deepIntervalCount, DayTime, 1);
    comparePhysicalState(baseline.firstDay, deep, "restored Deep Time continued into Day Time");

    auto day = restore(observed.firstDay);
    comparePhysicalState(baseline.firstDay, day, "restored Day Time tick 1");
    readRepeatedly(*day.snapshot);
    advanceRestored(day, workers, dayDuration);
    checkReceipt(day, deepIntervalCount, DayTime, 2);
    comparePhysicalState(baseline.secondDay, day, "restored Day Time continuation");
}
} // namespace
} // namespace derivean::engine::test::planetDiagnosticsReplay

int main() try {
    using namespace derivean::engine::test::planetDiagnosticsReplay;
    const auto baseline = runScenario(false);
    const auto observed = runScenario(true);
    checkInventory(*observed.initial.snapshot);
    checkInventory(*observed.fifth.snapshot);
    checkRemapBalance(*observed.initial.snapshot, *observed.first.snapshot);
    checkUnrelatedColumns(*observed.initial.snapshot, *baseline.initial.snapshot);
    comparePhysicalState(baseline.initial, observed.initial, "Deep Time k=0");
    comparePhysicalState(baseline.first, observed.first, "Deep Time k=1");
    comparePhysicalState(baseline.fifth, observed.fifth, "Deep Time k=5");
    comparePhysicalState(baseline.finalDeep, observed.finalDeep, "Deep Time k=16 after the reader stopped");
    comparePhysicalState(baseline.firstDay, observed.firstDay, "Day Time tick 1");
    comparePhysicalState(baseline.secondDay, observed.secondDay, "Day Time tick 2 after the reader stopped");
    checkRestoredContinuation(baseline, observed);
    std::puts("S09j | seed 42, 800 initial owners, 16 steps | physical replay, exact receipts and restoration PASS");
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09j planet diagnostics failed | %s\n", failure.what());
    return 1;
}
