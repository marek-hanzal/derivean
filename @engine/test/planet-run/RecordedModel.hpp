#pragma once
#include "RunExpectations.hpp"
#include "planet-run/service/PlanetRun.hpp"

namespace derivean::engine::test::planetChecks {
using planetRun::PlanetModel;
using planetRun::Snapshot;
using PlanetHistory = std::vector<std::shared_ptr<const Snapshot>>;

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

inline planetRun::Status boundary(const auto& run, Configuration configuration, std::uint64_t step) {
    auto status = settled(run, Phase::paused, std::chrono::minutes{30});
    require(status.configuration == configuration && status.targetStep == step,
            "changed seed, resolution, step count or target");
    checkTime(status.snapshot->sample->time, step, configuration.stepCount);
    require(planetRun::ageYears(status.snapshot->sample->time) ==
                checked(planetRun::ageYears(step, configuration.stepCount)),
            "age preview differs from accepted clock");
    return status;
}

} // namespace derivean::engine::test::planetChecks
