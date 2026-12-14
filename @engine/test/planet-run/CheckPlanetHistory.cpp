#include "CheckPlanetDerivation.hpp"
#include "CheckPlanetRefinement.hpp"
#include "CheckPlanetRun.hpp"
#include "CheckStepInputs.hpp"
#include "PlanetInventory.hpp"
#include "RecordedModel.hpp"
#include "planet-restart/FinalIntervalControl.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-view/ViewChecks.hpp"
#include <cstdio>

namespace derivean::engine::test {
namespace planetChecks {
namespace {
PlanetHistory runRoute(Configuration configuration, std::initializer_list<std::uint64_t> requests,
                       const PlanetHistory& reference = {}) {
    PlanetHistory history;
    planetRun::RunController<RecordedModel> run{RecordedModel{history}};
    accept(run.start(configuration));
    auto step = configuration.targetStep;
    const auto initial = boundary(run, configuration, step);
    const auto checkStop = [&](const planetRun::Status& status) {
        require(step + 1 == history.size() && status.snapshot == history.back() &&
                    status.runIdentity == initial.runIdentity,
                "command missed its published boundary");
    };
    checkStop(initial);
    if (step == 2) {
        checkStepInputs(run);
    }
    for (auto request : requests) {
        accept(run.advance(request));
        step += request;
        checkStop(boundary(run, configuration, step));
    }
    require(step == 5, "expected the fifth main step");
    printInventory(*history.back(), configuration);
    accept(run.advance(1));
    ++step;
    checkStop(boundary(run, configuration, step));
    require(reference.empty() || reference.size() == history.size(), "route length changed");
    for (std::size_t index = 0; index < history.size(); ++index) {
        const auto& snapshot = *history.at(index);
        require(snapshot.runIdentity == initial.runIdentity, "worker switched planets during a jump");
        checkTime(snapshot.sample->time, index, configuration.stepCount);
        require(snapshot.sample->matter->fields->revision == index + 1 && snapshot.motion &&
                    (index == 0 ? !snapshot.lastInterval : snapshot.lastInterval && snapshot.motion->substeps),
                "history lost a committed interval or revision");
        if (!reference.empty()) {
            compareInventory(snapshot, *reference.at(index), configuration.surfaceRefinements, index + 1);
        }
    }
    return history;
}

void checkInspection(const PlanetHistory& reference) {
    constexpr Configuration configuration{.targetStep = 2};
    planetRun::PlanetRun run;
    accept(run.start(configuration));
    auto current = boundary(run, configuration, 2);
    checkStepInputs(run);
    planetView::View view;
    for (unsigned step : {2, 3, 5}) {
        if (step != 2) {
            accept(run.advance(step == 3 ? 1 : 2));
            current = boundary(run, configuration, step);
        }
        checkPlanetView(*current.snapshot, view);
        const auto afterInspection = run.read();
        require(afterInspection.snapshot == current.snapshot && afterInspection.phase == Phase::paused &&
                    afterInspection.targetStep == step,
                "inspection changed a paused boundary");
        compareInventory(*current.snapshot, *reference.at(step), configuration.surfaceRefinements, step + 1);
    }
    accept(run.runTo(6));
    const auto sixth = boundary(run, configuration, 6);
    compareInventory(*sixth.snapshot, *reference.at(6), configuration.surfaceRefinements, 7);
}

void checkDaySecond(const PlanetHistory& history) {
    constexpr Configuration configuration{.surfaceRefinements = 0};
    auto current = planetRestart::finalBoundaryControl({.runIdentity = history.at(1)->runIdentity,
                                                        .configuration = configuration,
                                                        .targetStep = 1,
                                                        .phase = Phase::paused,
                                                        .snapshot = history.at(1)});
    WorkQueue queue{1};
    PlanetModel model;
    const auto count = configuration.stepCount;
    const auto final = current.snapshot;
    current.snapshot = checked(planetRun::computeBoundary(model, queue, current, {}, {}, true));
    require(current.snapshot->sample->matter == final->sample->matter && !current.snapshot->lastInterval,
            "Day Time entry moved matter or retained previous work");
    for (unsigned tick = 1; tick <= 128; ++tick) {
        const auto previous = current.snapshot;
        current.snapshot = checked(planetRun::computeBoundary(model, queue, current, {}, ExactSeconds{1, 128}, false));
        checkTime(current.snapshot->sample->time, count, count, TimeMode::DayTime, tick);
        const auto& receipt = current.snapshot->lastInterval;
        require(receipt && receipt->before.time == previous->sample->time &&
                    receipt->after.time == current.snapshot->sample->time &&
                    receipt->after.revision == count + tick + 1 && current.snapshot->motion &&
                    current.snapshot->motion->elapsedSeconds == 1. / 128,
                std::format("Day Time lost interval {} of 128", tick));
    }
    std::puts("S10 | seed 42, 200 initial owners, 128 moving Day Time intervals of 1/128 s PASS");
}

void compareYearZero(const PlanetHistory& history, Configuration configuration) {
    const auto reference = seededReference(configuration);
    compareInventory(*history.front(), reference, configuration.surfaceRefinements, 1);
    std::printf("S09 | seed %llu independent S08 year zero PASS\n",
                static_cast<unsigned long long>(configuration.seed));
}
} // namespace
} // namespace planetChecks

bool checkPlanetHistory() try {
    using namespace planetChecks;
    constexpr Configuration direct{.targetStep = 5};
    const auto reference = runRoute(direct, {});
    compareYearZero(reference, direct);
    checkPlanetRefinement(*reference.front(), *reference.at(1));
    const auto prepared = simulation::time::prepareDeepTimeSample(reference.front()->sample->time).value();
    WorkQueue oneWorker{1};
    const auto replay = checked(PlanetModel::advance(*reference.front(), prepared, oneWorker));
    compareInventory(*replay, *reference.at(1), direct.surfaceRefinements, 2);
    std::stop_source cancelled;
    cancelled.request_stop();
    require(!PlanetModel::advance(*reference.front(), prepared, oneWorker, cancelled.get_token()),
            "an obsolete boundary completed the private refinement");
    runRoute({}, {5}, reference);
    runRoute({}, {2, 2, 1}, reference);
    runRoute({}, {1, 1, 1, 1, 1}, reference);
    checkInspection(reference);
    constexpr Configuration other{.seed = 43, .targetStep = 5};
    const auto changed = runRoute(other, {});
    compareYearZero(changed, other);
    require(reference.front()->sample->matter->fields->components !=
                changed.front()->sample->matter->fields->components,
            "seeds 42 and 43 produced identical component columns");
    runRoute({.stepCount = 2 * Configuration{}.stepCount, .targetStep = 5}, {});
    constexpr Configuration quiet{
        .seed = 43, .stepCount = 2 * Configuration{}.stepCount, .targetStep = 5, .mixingAmplitude = 0};
    const auto unmixed = runRoute(quiet, {});
    compareYearZero(unmixed, quiet);
    runRoute({.seed = 43, .stepCount = quiet.stepCount, .mixingAmplitude = 0}, {5}, unmixed);
    const auto coarse = runRoute({.surfaceRefinements = 0, .targetStep = 2}, {1, 2});
    checkPlanetDerivation(*coarse.front());
    checkDaySecond(coarse);
    const auto otherCoarse = runRoute({.seed = 43, .surfaceRefinements = 0, .targetStep = 5}, {});
    for (unsigned step : {2, 5}) {
        checkForeignColumns(*coarse.at(step), *otherCoarse.at(step), *coarse.at(step + 1));
    }
    runRoute({.surfaceRefinements = 2, .targetStep = 5}, {});
    std::puts("S09 | every boundary through 6, S01/S04/S05 inventories and independent grids PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09 planet history failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
