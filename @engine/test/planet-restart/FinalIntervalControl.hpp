#pragma once
#include "gravity/fn/Gravity.hpp"
#include "planet-run/RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"

namespace derivean::engine::test::planetRestart {
// Independent test initial condition for the final 100 s. Copy the moving k=4 inventory, never
// mutate a published sample. The reference does not invoke the archive or simulate the intervening ages.
[[nodiscard]] inline planetRun::Status finalIntervalControl(planetRun::Status status) {
    constexpr std::uint64_t stepCount = 1'441'551'168'000'000;
    require(status.phase == planetRun::Phase::paused && status.snapshot && status.snapshot->motion &&
                status.snapshot->sample && status.configuration.stepCount == stepCount &&
                status.snapshot->sample->time == simulation::time::deepTimeBoundary(4, stepCount).value(),
            "expected the four-step initial condition for the mode transition");
    const auto& source = *status.snapshot;
    auto fields = std::make_shared<world::MaterialFields>(*source.sample->matter->fields);
    fields->revision = stepCount;
    auto matter = std::make_shared<world::MatterSnapshot>(*source.sample->matter);
    matter->fields = fields;
    const auto time = simulation::time::deepTimeBoundary(stepCount - 1, stepCount).value();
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
} // namespace derivean::engine::test::planetRestart
