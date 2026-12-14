#pragma once
#include "GravityBindings.hpp"
#include "GravityFrame.hpp"
#include "calculation-acceptance/Expect.hpp"
#include "calculation-execution/fn/ExecuteSample.hpp"
#include "sample-time/fn/SampleTimeOperations.hpp"
#include <span>

namespace derivean::engine::test {
struct GravityCycle {
    std::array<GravityFrame, 2> frames;
    world::Vector3Double probeMeters;
    double separationHalfMeters;
};

namespace gravityControl {
using Store = execution::SampleStore<clock::SampleTime, std::monostate>;

inline auto checked(auto result) {
    if (!result) {
        throw std::runtime_error(result.error());
    }
    return std::move(*result);
}

inline Store initialStore(clock::TimeMode mode, std::span<const world::MaterialPointInput> points) {
    const auto time = mode == clock::TimeMode::DeepTime ? clock::deepTimeBoundary(0, 1)
                                                        : clock::enterDayTime(clock::deepTimeBoundary(1, 1).value());
    world::MatterView initial;
    if (auto result = simulation::commitMatter(initial, points, spheres::sphereLayout()); !result) {
        throw std::runtime_error(result.error());
    }
    return Store{{initial, time.value(), {}}};
}

inline Store initialStore(clock::TimeMode mode) {
    return initialStore(mode, spheres::ironSpheres(spheres::Configuration::alongX));
}

inline GravityFrame frame(const world::MatterView& matter) {
    auto [field, assembled] = binding::assemble({matter->fields});
    require(field.value != nullptr, assembled.value.reason);
    auto [reading, sampled] = binding::sample({matter->fields}, field, {spheres::probeMeters});
    require(reading.value.has_value(), sampled.value.reason);
    auto readings =
        checked(simulation::thermal::readThermodynamics({{simulation::thermodynamics::ironLaw()}}, matter->fields));
    return {matter, std::move(field.value), *reading.value, std::move(readings)};
}

inline auto beginTurn(Store& store, Observations& observations, Request request = {}) {
    const auto current = store.read();
    const auto& time = current->time;
    const auto prepared = time.mode == clock::TimeMode::DeepTime ? clock::prepareDeepTimeSample(time)
                                                                 : clock::prepareDayTimeSample(time, 1);
    require(prepared.has_value(), "cannot prepare gravity sample");
    const auto revision = current->matter->fields->revision;
    const auto root = interval::rootInterval(revision);
    return execution::beginSample<Control>(store, current, *prepared, Bindings{revision, request, observations},
                                           {{1, "external", request.firstPoint, root}, {1, "gravity", 0, root}});
}

inline void compareReading(const simulation::gravity::GravitySample& actual,
                           const simulation::gravity::GravitySample& expected) {
    const auto& acceleration = actual.accelerationMetersPerSecondSquared;
    const auto& reference = expected.accelerationMetersPerSecondSquared;
    compare(actual.potentialJoulesPerKilogram, expected.potentialJoulesPerKilogram, "gravity potential J/kg");
    compare(acceleration.coordinateX, reference.coordinateX, "gravity X m/s^2");
    compare(acceleration.coordinateY, reference.coordinateY, "gravity Y m/s^2");
    compare(acceleration.coordinateZ, reference.coordinateZ, "gravity Z m/s^2");
}

inline execution::ExecutionStatus execute(auto& attempt, WorkQueue& queue, std::size_t budget) {
    const auto result = execution::executeSample(attempt, queue, budget);
    if (!result) {
        throw std::runtime_error(result.error().reason);
    }
    return *result;
}

inline GravityFrame advance(Store& store, WorkQueue& queue, Observations& observations, Request request) {
    const auto before = store.read();
    auto attempt = beginTurn(store, observations, request);
    const auto targetTime = attempt.targetTime;
    const auto paused = execute(attempt, queue, Control::plan.nodes.size() - 1);
    require(paused == execution::ExecutionStatus::paused && store.read() == before && observations.readings.empty() &&
                observations.trials.size() == 1 && !observations.trials.front().expired(),
            "private gravity must survive a pause without publication");
    const auto status = execute(attempt, queue, std::numeric_limits<std::size_t>::max());
    const auto current = store.read();
    const std::size_t passes = request.repeat ? 2 : 1;
    require(status == execution::ExecutionStatus::committed && current == attempt.published &&
                current->time == targetTime &&
                current->matter->fields->revision == before->matter->fields->revision + 1 &&
                observations.readings.size() == passes && observations.energiesJoules.size() == passes &&
                observations.forcesNewtons.size() == passes && observations.trials.size() == passes &&
                attempt.counts.repetitions == passes - 1 && attempt.counts.wakes == passes &&
                attempt.counts.acceptedIntervals == 1,
            "gravity sample did not publish exactly one accepted transition");
    auto committed = frame(current->matter);
    for (std::size_t pass = 0; pass < passes; ++pass) {
        require(observations.trials[pass].expired(), "published sample retained a trial field");
        if (pass > 0) {
            const auto& first = observations.trials.front();
            const auto& trial = observations.trials[pass];
            require(first.owner_before(trial) || trial.owner_before(first), "repeat reused a private gravity field");
        }
        compareReading(observations.readings[pass], committed.reading);
        require(observations.forcesNewtons[pass] == observations.forcesNewtons[0], "changed force during replay");
        compare(observations.energiesJoules[pass], observations.energiesJoules[0], "repeated gravity energy J");
    }
    return committed;
}

inline GravityCycle run(clock::TimeMode mode, std::size_t workers, Request request, Observations& observations) {
    auto store = initialStore(mode);
    auto initial = frame(store.read()->matter);
    WorkQueue queue{workers};
    auto moved = advance(store, queue, observations, request);
    return {{std::move(initial), std::move(moved)}, spheres::probeMeters, spheres::offsetMeters};
}
} // namespace gravityControl

[[nodiscard]] inline GravityCycle runGravityCycle() {
    gravityControl::Observations observations;
    return gravityControl::run(simulation::time::TimeMode::DayTime, 2, {}, observations);
}
} // namespace derivean::engine::test
