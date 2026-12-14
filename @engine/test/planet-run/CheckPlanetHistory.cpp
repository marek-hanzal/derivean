#include "CheckPlanetRefinement.hpp"
#include "CheckPlanetRun.hpp"
#include "CheckStepInputs.hpp"
#include "PlanetInventory.hpp"
#include "RunExpectations.hpp"
#include "interval/fn/Intervals.hpp"
#include "planet-run/fn/CompositionRefinement.hpp"
#include "planet-run/fn/PlanetDerivation.hpp"
#include "planet-run/service/PlanetRun.hpp"
#include "planet-view/ViewChecks.hpp"
#include <array>
#include <cstdio>
#include <utility>

namespace derivean::engine::test {
namespace planetChecks {
namespace {
using planetRun::PlanetModel;
using planetRun::Snapshot;
using PlanetHistory = std::vector<std::shared_ptr<const Snapshot>>;

template <class Base>
concept AcceptsPlanetDerivation =
    requires(Base&& base) { planetRun::planetDerivation(std::forward<Base>(base), std::size_t{}, std::stop_token{}); };

static_assert(AcceptsPlanetDerivation<const Snapshot&>);
static_assert(!AcceptsPlanetDerivation<Snapshot>);
static_assert(!AcceptsPlanetDerivation<const Snapshot>);

// Only the worker appends. Read the log after settling a command under the controller lock.
struct RecordedModel {
    using Snapshot = planetRun::Snapshot;
    PlanetHistory& history;

    PlanetModel::Result initialize(Configuration configuration, std::uint64_t runIdentity, std::stop_token cancellation,
                                   WorkQueue& queue) {
        require(history.empty(), "planet initialized twice");
        return record(PlanetModel::initialize(configuration, runIdentity, cancellation, queue));
    }

    PlanetModel::Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                                WorkQueue& queue, std::stop_token cancellation) {
        require(!history.empty() && &base == history.back().get(), "worker skipped a committed planet");
        return record(PlanetModel::advance(base, prepared, queue, cancellation));
    }

    PlanetModel::Result record(PlanetModel::Result result) {
        if (result) {
            history.push_back(*result);
        }
        return result;
    }
};

planetRun::Status boundary(const auto& run, Configuration configuration, std::uint64_t step) {
    auto status = settled(run, Phase::paused, std::chrono::seconds{300});
    require(status.configuration == configuration && status.targetStep == step,
            "changed seed, resolution, step count or target");
    checkTime(status.snapshot->sample->time, step, configuration.stepCount);
    require(planetRun::ageYears(status.snapshot->sample->time) ==
                checked(planetRun::ageYears(step, configuration.stepCount)),
            "age preview differs from accepted clock");
    return status;
}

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
        const auto& expected = reference.empty() ? history.at(index == 0 ? 0 : 1) : reference.at(index);
        compareInventory(snapshot, *expected, configuration.surfaceRefinements, index + 1);
    }
    return history;
}

void checkDayTime(planetRun::PlanetRun& run, const planetRun::Status& final) {
    const auto& snapshot = *final.snapshot;
    const auto& sample = *snapshot.sample;
    const auto verify = [&](unsigned tick) {
        const auto status = settled(run);
        const auto& current = *status.snapshot;
        require(status.runIdentity == final.runIdentity && status.configuration == final.configuration &&
                    status.targetStep == 8,
                "Day Time replaced the run or carried excess steps");
        checkTime(current.sample->time, 8, 8, TimeMode::DayTime, tick);
        compareInventory(current, snapshot, final.configuration.surfaceRefinements,
                         sample.matter->fields->revision + tick);
        return status.snapshot;
    };
    accept(run.enterDayTime());
    const auto entered = verify(0);
    require(entered->sample->matter == sample.matter && entered->sample->continuation == sample.continuation,
            "Day Time entry reinitialized the planet");
    reject(run.enterDayTime(), "duplicate Day Time entry");
    reject(run.advanceDayTime(0), "zero Day Time interval");
    reject(run.advanceDayTime(-1), "negative Day Time interval");
    reject(run.advance(1), "Deep Time jump after entry");
    require(run.read().snapshot == entered, "invalid Day Time request changed the planet");
    for (unsigned tick = 1; tick <= 128; ++tick) {
        accept(run.advanceDayTime(ExactSeconds{1, 128}));
        verify(tick);
    }
    require(run.read().snapshot->sample->time.elapsedSeconds == sample.time.elapsedSeconds + 1,
            "128 accepted Day Time samples did not add exactly one second");
    std::puts("S09 | 7 + 5 -> 8/8 at 4568000000 years, explicit Day Time +128/128 s PASS");
}

void checkFinalBoundary(const PlanetHistory& reference) {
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
    accept(run.runTo(7));
    const auto seventh = boundary(run, configuration, 7);
    compareInventory(*seventh.snapshot, *reference.at(1), configuration.surfaceRefinements, 8);
    accept(run.advance(5));
    const auto final = boundary(run, configuration, 8);
    compareInventory(*final.snapshot, *reference.at(1), configuration.surfaceRefinements, 9);
    checkDayTime(run, final);
}

void checkInvalidRefinementViews(const Snapshot& snapshot) {
    const auto& matter = snapshot.sample->matter;
    const auto pointLimit = snapshot.initialPointCount + planetRun::maximumAddedCompositionPoints;
    const auto interval = simulation::time::prepareDeepTimeSample(snapshot.sample->time).value();
    const auto root = simulation::interval::rootInterval(matter->fields->revision);
    const simulation::graph::CalculationContext context{1, root, interval.physical, 0};

    const auto request = planetRun::compositionRefinement(matter, snapshot.layerByPoint, pointLimit);
    const std::array<world::MatterView, 2> invalidViews{nullptr, std::make_shared<const world::MatterSnapshot>()};
    for (const auto& invalid : invalidViews) {
        require(!request(invalid, context), "refinement accepted a candidate without matter fields");
        const auto invalidSource = planetRun::compositionRefinement(invalid, snapshot.layerByPoint, pointLimit);
        require(!invalidSource(matter, context), "refinement accepted a source without matter fields");
    }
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
    checkInvalidRefinementViews(*reference.front());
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
    checkFinalBoundary(reference);
    constexpr Configuration other{.seed = 43, .targetStep = 5};
    const auto changed = runRoute(other, {});
    compareYearZero(changed, other);
    require(reference.front()->sample->matter->fields->components !=
                changed.front()->sample->matter->fields->components,
            "seeds 42 and 43 produced identical component columns");
    runRoute({.stepCount = 16, .targetStep = 5}, {});
    constexpr Configuration quiet{.seed = 43, .stepCount = 16, .targetStep = 5, .mixingAmplitude = 0};
    const auto stationary = runRoute(quiet, {});
    compareYearZero(stationary, quiet);
    compareInventory(*stationary.at(5), *stationary.front(), quiet.surfaceRefinements, 6);
    const auto coarse = runRoute({.surfaceRefinements = 0, .targetStep = 2}, {1, 2});
    const auto otherCoarse = runRoute({.seed = 43, .surfaceRefinements = 0, .targetStep = 5}, {});
    for (unsigned step : {2, 5}) {
        checkForeignColumns(*coarse.at(step), *otherCoarse.at(step));
    }
    runRoute({.surfaceRefinements = 2, .targetStep = 5}, {});
    std::puts("S09 | every boundary through 6, S01/S04/S05 inventories and independent grids PASS");
    return true;
} catch (const std::exception& failure) {
    std::fprintf(stderr, "S09 planet history failed | %s\n", failure.what());
    return false;
}
} // namespace derivean::engine::test
