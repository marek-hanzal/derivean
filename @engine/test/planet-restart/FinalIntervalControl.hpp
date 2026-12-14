#pragma once
#include "gravity/fn/Gravity.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"

namespace derivean::engine::test::planetRestart {
namespace detail {
// Independent test initial condition only. Copy the moving inventory and bind all columns to the
// new source. The reference does not invoke the archive or simulate the intervening ages.
[[nodiscard]] inline planetRun::Status boundaryControl(planetRun::Status status, std::uint64_t sourceStep,
                                                       std::uint64_t remainingSteps) {
    constexpr std::uint64_t stepCount = 1'441'551'168'000'000;
    require(status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->motion &&
                status.snapshot->sample && status.configuration.stepCount == stepCount &&
                status.snapshot->sample->time == simulation::time::deepTimeBoundary(sourceStep, stepCount).value(),
            std::format("expected step {} for the mode transition control", sourceStep));
    const auto time = simulation::time::deepTimeBoundary(stepCount - remainingSteps, stepCount).value();
    const auto& source = *status.snapshot;
    auto fields = std::make_shared<world::MaterialFields>(*source.sample->matter->fields);
    fields->revision = time.step + 1;
    auto matter = std::make_shared<world::MatterSnapshot>(*source.sample->matter);
    matter->fields = fields;
    auto sample =
        std::make_shared<const seededPlanet::Store::Sample>(seededPlanet::Store::Sample{std::move(matter), time, {}});
    auto mechanics = source.mechanics;
    mechanics.field = planetChecks::checked(simulation::gravity::assembleGravityField(fields));
    auto reference = source.reference;
    reference.fields = fields;
    auto report = std::make_shared<simulation::motion::MotionReport>();
    report->acceleration = source.motion->acceleration;
    status.snapshot = std::make_shared<const planetRun::Snapshot>(
        status.runIdentity, std::move(sample),
        planetRun::MaterialColumn::States(source.material.begin(), source.material.end()), std::move(mechanics),
        source.layerByPoint, std::move(reference), source.version, source.initialPointCount, std::move(report));
    status.origin.reset();
    status.targetStep = status.configuration.targetStep = time.step;
    return status;
}
} // namespace detail

[[nodiscard]] inline planetRun::Status finalIntervalControl(planetRun::Status status) {
    return detail::boundaryControl(std::move(status), 4, 1);
}

[[nodiscard]] inline planetRun::Status finalBoundaryControl(const planetRun::Status& status) {
    return detail::boundaryControl(status, 1, 0);
}
} // namespace derivean::engine::test::planetRestart
