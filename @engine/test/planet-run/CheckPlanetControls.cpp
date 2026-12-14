#include "CheckPlanetRun.hpp"
#include "CheckStepInputs.hpp"
#include "TransferModel.hpp"
#include "calculation-samples/EventMatter.hpp"
#include "planet-view/ViewChecks.hpp"
#include "planetary-light/CheckPlanetaryLight.hpp"
#include <cstdio>
#include <limits>

namespace derivean::engine::test {
namespace planetChecks {
namespace {
using History = std::vector<TransferStore::View>;
using TransferStatus = planetRun::RunStatus<TransferSnapshot>;
constexpr auto maximumInteger = std::numeric_limits<std::uint64_t>::max();

void checkTransfer(const TransferStore::View& sample, std::uint64_t step, std::uint64_t count) {
    checkTime(sample->time, step, count);
    require(sample->matter->fields->revision == step + 1, "transfer skipped a revision");
    const auto energies = eventEnergies(sample->matter);
    const auto transferred = 10. * step;
    compare(energies[0], 1000 - transferred, "source J");
    compare(energies[1], 100 + transferred, "recipient J");
    compare(energies[0] + energies[1], 1100, "combined J");
    compare(sample->continuation.receivedJoules, transferred, "continuation J");
}

void compareHistory(const History& history, const History& reference) {
    require(history.size() == 7 && reference.size() == history.size(), "expected steps zero through six");
    for (std::size_t step = 0; step < history.size(); ++step) {
        const auto& sample = history[step];
        const auto& expected = reference[step];
        checkTransfer(sample, step, Configuration{}.stepCount);
        compareMatter(*sample->matter->fields, *expected->matter->fields);
        require(sample->time == expected->time && sample->continuation == expected->continuation &&
                    sample->matter->entries == expected->matter->entries,
                std::format("step {} changed the clock, continuation or index", step));
    }
}

void requireBoundary(const TransferStatus& status, std::uint64_t step, std::uint64_t target) {
    require(status.targetStep == target && status.snapshot && status.snapshot->runIdentity == status.runIdentity,
            "lost the transfer target or published a stale snapshot");
    checkTransfer(status.snapshot->sample, step, status.configuration.stepCount);
}

History jumps(std::uint64_t start, std::initializer_list<std::uint64_t> requests) {
    History history;
    TransferRun run{TransferModel{history}};
    accept(run.start({.targetStep = start}));
    auto step = start;
    requireBoundary(settled(run), step, step);
    for (const auto request : requests) {
        accept(run.advance(request));
        step += request;
        requireBoundary(settled(run), step, step);
    }
    accept(run.advance(1));
    requireBoundary(settled(run), 6, 6);
    return history;
}

void checkPauseAndFailure(const History& reference, bool fail) {
    History history;
    Hold hold;
    std::atomic<bool> corrupt{fail};
    TransferRun run{TransferModel{history, &hold, nullptr, &corrupt}};
    accept(run.start({.targetStep = 5}));
    hold.wait();
    const auto second = run.read();
    requireBoundary(second, 2, 5);
    require(second.phase == Phase::running, "blocked third step must still be running");
    reject(run.advance(5), "repeated jump");
    reject(run.runTo(7), "competing target");
    reject(run.start({.stepCount = 0}), "invalid restart");
    if (!fail) {
        accept(run.pause());
        reject(run.advance(2), "jump during pending pause");
        reject(run.resume(), "resume during pending pause");
        require(run.read().phase == Phase::pauseRequested && run.read().snapshot == second.snapshot,
                "pause exposed an unfinished third step or completed too early");
    }
    hold.proceed.release();
    if (fail) {
        const auto rejected = settled(run, Phase::failed);
        requireBoundary(rejected, 2, 5);
        require(rejected.snapshot == second.snapshot && rejected.error.contains("balance") && history.size() == 3,
                "failed third transfer must retain step two, its target and the balance diagnostic");
        corrupt.store(false);
    } else {
        requireBoundary(settled(run), 3, 5);
    }
    requireBoundary(second, 2, 5);
    accept(run.resume());
    requireBoundary(settled(run), 5, 5);
    accept(run.advance(1));
    requireBoundary(settled(run), 6, 6);
    compareHistory(history, reference);
}

void checkReplacement(bool duringInitialization) {
    History history;
    Hold hold;
    TransferModel model{history};
    (duringInitialization ? model.holdInitialization : model.holdThird) = &hold;
    TransferRun run{model};
    accept(run.start({.targetStep = 5}));
    hold.wait();
    const auto old = run.read();
    if (duringInitialization) {
        require(!old.snapshot && old.phase == Phase::initializing, "unfinished creation exposed a world");
        accept(run.pause());
    } else {
        requireBoundary(old, 2, 5);
    }
    constexpr Configuration replacement{0, 0, 16, 1};
    accept(run.start(replacement));
    const auto building = run.read();
    require(building.runIdentity != old.runIdentity && building.configuration == replacement &&
                building.phase == Phase::initializing && !building.snapshot,
            "new configuration inherited an unfinished run");
    accept(run.pause());
    hold.proceed.release();
    const auto paused = settled(run);
    requireBoundary(paused, 0, 1);
    require(history.size() == (duringInitialization ? 2 : 5) && history.back() == paused.snapshot->sample &&
                paused.runIdentity == building.runIdentity && paused.configuration == replacement,
            "expected the superseded worker to finish before publishing the replacement");
    accept(run.resume());
    requireBoundary(settled(run), 1, 1);
}

void checkCompetingRequests() {
    History history;
    Hold hold;
    TransferRun run{TransferModel{history, &hold}};
    accept(run.start({}));
    requireBoundary(settled(run), 0, 0);
    planetRun::CommandResult relative;
    std::jthread sender([&] {
        relative = run.advance(5);
    });
    const auto absolute = run.runTo(7);
    sender.join();
    hold.wait();
    require(relative.has_value() != absolute.has_value(), "exactly one overlapping jump must be accepted");
    reject(relative ? absolute : relative, "overlapping jump");
    const auto target = relative ? 5 : 7;
    requireBoundary(run.read(), 2, target);
    hold.proceed.release();
    requireBoundary(settled(run), target, target);
}

void checkInvalidAndLargeInputs() {
    History history;
    std::atomic<InitializationFault> fault{InitializationFault::none};
    TransferRun run{TransferModel{history, nullptr, nullptr, nullptr, &fault}};
    reject(run.advance(1), "jump without a world");
    reject(run.start({.stepCount = 0}), "zero steps");
    require(run.read().phase == Phase::empty && !run.read().snapshot, "invalid start created a world");
    constexpr Configuration wide{maximumInteger, 2, maximumInteger, 3};
    accept(run.start(wide));
    const auto before = settled(run);
    requireBoundary(before, 3, 3);
    checkStepInputs(run);
    require(!planetRun::ageYears(5, -1) && !planetRun::ageYears(-1, maximumInteger) && !planetRun::ageYears(0, 0),
            "age preview accepted a negative index or nonpositive step count");
    require(before.configuration == wide &&
                checked(planetRun::ageYears(maximumInteger - 1, maximumInteger)) * maximumInteger ==
                    ExactSeconds{4'568'000'000} * (maximumInteger - 1),
            "64-bit age preview, seed or division lost precision");
    reject(run.start({.surfaceRefinements = 3}), "unsupported refinement");
    reject(run.start({.stepCount = 8, .targetStep = 9}), "target beyond end");
    reject(run.runTo(2), "backward movement");
    reject(run.enterDayTime(), "early Day Time");
    reject(run.advanceDayTime(1), "Day Time interval during generation");
    require(run.read().snapshot == before.snapshot && run.read().configuration == wide,
            "invalid input replaced the committed planet");
    for (auto invalid : {InitializationFault::failure, InitializationFault::staleRun,
                         InitializationFault::wrongRevision, InitializationFault::wrongTime}) {
        fault.store(invalid);
        accept(run.start({.stepCount = 8, .targetStep = 2}));
        const auto failed = settled(run, Phase::failed);
        require(!failed.snapshot && failed.runIdentity != before.runIdentity && failed.targetStep == 2,
                "failed or inconsistent publication exposed a planet");
    }
    fault.store(InitializationFault::none);
    accept(run.resume());
    requireBoundary(settled(run), 2, 2);
    checkStepInputs(run);
    accept(run.advance(maximumInteger));
    requireBoundary(settled(run), 8, 8);
    reject(run.advance(1), "jump at final boundary");
    requireBoundary(settled(run), 8, 8);
}
} // namespace
} // namespace planetChecks

bool checkPlanetControls() try {
    using namespace planetChecks;
    const auto reference = jumps(5, {});
    compareHistory(jumps(0, {5}), reference);
    compareHistory(jumps(0, {2, 2, 1}), reference);
    compareHistory(jumps(0, {1, 1, 1, 1, 1}), reference);
    for (bool variant : {false, true}) {
        checkPauseAndFailure(reference, variant);
        checkReplacement(variant);
    }
    checkCompetingRequests();
    checkInvalidAndLargeInputs();
    checkViewControls();
    checkPlanetaryLight();
    std::puts("S09 | transfer 950/150 J at 5, 940/160 J at 6, pause, retry, replacement and gaps PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09 controls failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
