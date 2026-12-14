#pragma once
#include "gravity/fn/Gravity.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"

namespace derivean::engine::test::planetRestart {
// Independent test initial condition only. Copy the moving inventory and bind all columns to the
// new source. The reference does not invoke the archive or simulate the intervening ages.
[[nodiscard]] inline std::shared_ptr<const planetRun::Snapshot> copyBoundary(const planetRun::Snapshot& source,
                                                                             const simulation::time::SampleTime& time,
                                                                             std::uint64_t revision) {
    require(source.sample && source.sample->matter && source.sample->matter->fields && source.motion,
            "a test boundary requires a complete motion snapshot");
    auto fields = std::make_shared<world::MaterialFields>(*source.sample->matter->fields);
    fields->revision = revision;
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
    return std::make_shared<const planetRun::Snapshot>(
        source.runIdentity, std::move(sample),
        planetRun::MaterialColumn::States(source.material.begin(), source.material.end()), std::move(mechanics),
        source.layerByPoint, std::move(reference), source.version, source.initialPointCount, std::move(report));
}

namespace detail {
[[nodiscard]] inline planetRun::Status boundaryControl(planetRun::Status status, std::uint64_t sourceStep,
                                                       std::uint64_t remainingSteps) {
    constexpr std::uint64_t stepCount = 1'441'551'168'000'000;
    require(status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->motion &&
                status.snapshot->sample && status.configuration.stepCount == stepCount &&
                status.snapshot->sample->time == simulation::time::deepTimeBoundary(sourceStep, stepCount).value(),
            std::format("expected step {} for the mode transition control", sourceStep));
    const auto time = simulation::time::deepTimeBoundary(stepCount - remainingSteps, stepCount).value();
    status.snapshot = copyBoundary(*status.snapshot, time, time.step + 1);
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
