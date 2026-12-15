#include "Replay.hpp"
#include "planet-restart/FinalIntervalControl.hpp"
#include "planet-restart/RestartFiles.hpp"
#include "planet-restoration/fn/PlanetRestoration.hpp"
#include "planet-run/fn/DescribeRevision.hpp"
#include "planet-storage/service/PlanetStorage.hpp"
#include <cstdio>
#include <sstream>

namespace derivean::engine::test::motionReplay {
namespace {
Status loadMovingControl(planetRun::PlanetRun& run, const Status& fourth, const std::filesystem::path& path) {
    const auto control = planetRestart::finalIntervalControl(fourth);
    planetRestart::writeSave(path, checked(planetRestoration::encode(control)));
    planetStorage::PlanetStorage storage{run, planetStorage::planetCodec()};
    const auto number = checked(storage.loadPlanet(path));
    const auto deadline = std::chrono::steady_clock::now() + std::chrono::minutes{5};
    while (std::chrono::steady_clock::now() < deadline) {
        storage.pump();
        auto [status, operation] = storage.read();
        require(operation && operation->number == number, "lost the load operation for the moving control");
        if (operation->phase == planetStorage::OperationPhase::succeeded) {
            require(status.phase == Phase::paused && status.snapshot &&
                        status.origin == planetRun::describeRevision(*control.snapshot),
                    "the moving boundary was not installed at its original time");
            compareBoundary(*control.snapshot, *status.snapshot, "last Deep Time start", BoundaryScope::instant);
            return status;
        }
        require(operation->phase == planetStorage::OperationPhase::pending, operation->error);
        std::this_thread::sleep_for(std::chrono::milliseconds{1});
    }
    throw std::runtime_error("timeout waiting for the moving control to load");
}

void compareShifted(const Snapshot& expected, const Snapshot& actual, std::uint64_t revision) {
    require(expected.lastInterval && actual.lastInterval, "clock shift lost an interval receipt");
    const auto shifted = planetRestart::copyBoundary(expected, actual.sample->time, revision);
    compareBoundary(*shifted, actual, "same duration at a different clock origin", BoundaryScope::fieldsOnly);
    std::stringstream storage{std::ios::in | std::ios::out | std::ios::binary};
    const auto compareWork = [&](const Snapshot& snapshot, bool record) {
        planetRestart::FieldEvidence evidence{storage, "same duration work", record};
        observeReport(evidence, *snapshot.motion);
        evidence.finish();
    };
    compareWork(expected, true);
    compareWork(actual, false);
}
} // namespace

void checkDayTime(const Route& route, const std::filesystem::path& path) {
    constexpr auto count = configuration.stepCount;
    planetRun::PlanetRun run;
    const auto before = loadMovingControl(run, route.at(4), path);
    checkTime(before.snapshot->sample->time, count - 1, count);
    accept(run.advance(5));
    const auto final = boundary(run, before.configuration, count);
    checkInterval(*before.snapshot, *final.snapshot);
    compareShifted(*route.at(5).snapshot, *final.snapshot, count + 1);
    reject(run.advance(1), "advance beyond the last Deep Time boundary");
    accept(run.enterDayTime());
    const auto entered = settled(run);
    checkTime(entered.snapshot->sample->time, count, count, TimeMode::DayTime);
    require(entered.snapshot->sample->matter == final.snapshot->sample->matter &&
                entered.snapshot->sample->continuation == final.snapshot->sample->continuation &&
                entered.runIdentity == final.runIdentity && entered.configuration == final.configuration &&
                entered.targetStep == count,
            "Day Time entry replaced the moving planet or carried excess steps");
    compareBoundary(*planetRestart::copyBoundary(*final.snapshot, entered.snapshot->sample->time, count + 1),
                    *entered.snapshot, "entry without a physical interval", BoundaryScope::instant);
    reject(run.enterDayTime(), "duplicate Day Time entry");
    reject(run.advanceDayTime(0), "zero duration");
    reject(run.advanceDayTime(-1), "negative duration");
    reject(run.advance(1), "Deep Time jump after entry");
    require(run.read().snapshot == entered.snapshot, "invalid Day Time request changed the planet");
    accept(run.advanceDayTime(intervalSeconds));
    const auto first = settled(run, Phase::paused, std::chrono::minutes{5});
    checkTime(first.snapshot->sample->time, count, count, TimeMode::DayTime, intervalSeconds * 128);
    checkInterval(*entered.snapshot, *first.snapshot);
    compareShifted(*route.at(6).snapshot, *first.snapshot, count + 2);

    accept(run.advanceDayTime(ExactSeconds{1, 128}));
    const auto next = settled(run, Phase::paused, std::chrono::minutes{5});
    checkTime(next.snapshot->sample->time, count, count, TimeMode::DayTime, intervalSeconds * 128 + 1);
    checkInterval(*first.snapshot, *next.snapshot);
    checkDayContinuation(first, *next.snapshot);
    std::puts("S10 | moving Deep -> Day, equal durations and restored Day +1/128 s PASS");
}
} // namespace derivean::engine::test::motionReplay
