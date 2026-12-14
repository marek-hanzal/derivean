#include "Replay.hpp"
#include "planet-diagnostics-replay/CheckDiagnosticInventory.hpp"
#include "planet-restart/RestartFiles.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/CheckPlanetDerivation.hpp"
#include "planet-run/CheckPlanetRefinement.hpp"
#include <cstdio>

namespace derivean::engine::test::motionReplay {
namespace {
using std::filesystem::path;

void verify(const path& directory, unsigned step, const Snapshot& snapshot, bool record, bool restored = false) {
    checkTime(snapshot.sample->time, step, configuration.stepCount);
    require(snapshot.sample->matter->fields->revision == step + 1 && snapshot.initialPointCount == 200,
            "wrong publication revision or initial owner count");
    planetRestart::FieldEvidence state{directory / std::format("step-{}", step), record};
    planetRestart::observePlanet(state, snapshot);
    state.finish();
    if (step == 0 || restored) {
        checkInstant(snapshot);
        return;
    }
    planetRestart::FieldEvidence work{directory / std::format("interval-{}", step), record};
    observeReport(work, *snapshot.motion);
    work.finish();
}

void reference(const path& directory) {
    PlanetHistory history;
    planetRun::RunController<RecordedModel> run{RecordedModel{history}};
    accept(run.start(configuration));
    const auto initial = boundary(run, configuration, 0);
    accept(run.advance(5));
    const auto fifth = boundary(run, configuration, 5);
    accept(run.advance(1));
    const auto sixth = boundary(run, configuration, 6);
    require(history.size() == 7 && history.front() == initial.snapshot && history.at(5) == fifth.snapshot &&
                history.back() == sixth.snapshot,
            "jump skipped an intermediate publication");
    // No material or diagnostic reads until the unobserved route has committed the continuation.
    for (unsigned step = 0; step < history.size(); ++step) {
        if (step > 0) {
            checkInterval(*history[step - 1], *history[step]);
        }
        verify(directory, step, *history[step], true);
    }
    std::puts("S10 | +5 then +1, all seven publications recorded");
    std::fflush(stdout);
    checkPlanetRefinement(*history.front(), *history.at(1));
    checkPlanetDerivation(*history.front());
}

void save(const path& directory) {
    const auto route = observeSingles(directory / "moving.planet");
    for (unsigned step = 0; step < route.size(); ++step) {
        verify(directory, step, *route.at(step).snapshot, false);
    }
    const auto& fifth = route.at(5);
    std::puts("S10 | five +1, passive reads, v2 at k=5 and further +1 PASS");
    std::fflush(stdout);
    checkDayTime(route, directory / "transition.planet");
    checkRollback(*fifth.snapshot, *route.at(6).snapshot);
}

void checkLongIntervals() {
    constexpr Configuration longRoot{.seed = 42, .surfaceRefinements = 0, .stepCount = totalSeconds / 100};
    planetRun::PlanetRun run;
    accept(run.start(longRoot));
    auto previous = boundary(run, longRoot, 0);
    for (unsigned step = 1; step <= 6; ++step) {
        accept(run.advance(1));
        auto current = boundary(run, longRoot, step);
        checkInterval(*previous.snapshot, *current.snapshot);
        const auto& report = *current.snapshot->motion;
        require(report.substeps > 1, "100 s did not exercise the stability limit");
        std::puts(
            std::format("S10 | seed 42, 200 initial owners, step {} at {} s | {} substeps, {} to {} s | residual {} J",
                        step, 100 * step, report.substeps, report.shortestSubstepSeconds, report.longestSubstepSeconds,
                        report.balance.energyResidualJoules)
                .c_str());
        std::fflush(stdout);
        previous = std::move(current);
    }
}

void resume(const path& directory) {
    const auto bytes = planetRestart::readSave(directory / "moving.planet");
    auto restored = checked(planetRestoration::decode(bytes, 1, 1));
    auto expected = configuration;
    expected.targetStep = 5;
    require(restored.phase == Phase::paused && restored.snapshot && restored.runIdentity != 1 &&
                restored.snapshot->runIdentity == restored.runIdentity && restored.configuration == expected &&
                restored.targetStep == 5 &&
                restored.origin == planetRun::Revision{1, 6, restored.snapshot->sample->time},
            "fresh process lost the saved clock, identity, configuration or revision");
    verify(directory, 5, *restored.snapshot, false, true);
    planetDiagnosticsReplay::readRepeatedly(*restored.snapshot);
    WorkQueue queue{1};
    advance(restored, queue);
    verify(directory, 6, *restored.snapshot, false);
    std::puts("S10 | fresh process, one worker, restored k=5 and further +1 PASS");
}
} // namespace
} // namespace derivean::engine::test::motionReplay

int main(int count, char** arguments) try {
    using namespace derivean::engine::test::motionReplay;
    if (count != 3 || !std::filesystem::is_directory(arguments[2])) {
        throw std::invalid_argument("expected reference|save|resume|limit|long and an existing test directory");
    }
    const std::string_view action = arguments[1];
    if (action == "reference") {
        reference(arguments[2]);
    } else if (action == "save") {
        save(arguments[2]);
    } else if (action == "resume") {
        resume(arguments[2]);
    } else if (action == "limit") {
        checkPressureLimit();
    } else if (action == "long") {
        checkLongIntervals();
    } else {
        throw std::invalid_argument("unknown motion replay action");
    }
    return 0;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S10 motion replay failed | %s\n", failure.what());
    return 1;
}
