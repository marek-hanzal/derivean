#pragma once
#include "planet-run/schema/Snapshot.hpp"
#include "planet-run/service/RunController.hpp"

namespace derivean::engine::planetRun {
struct PlanetModel {
    using Snapshot = planetRun::Snapshot;
    using Result = std::expected<std::shared_ptr<const Snapshot>, std::string>;

    static Result initialize(Configuration configuration, std::uint64_t runIdentity, std::stop_token cancellation,
                             WorkQueue& queue);
    static Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared, WorkQueue& queue);
};

using PlanetRun = RunController<PlanetModel>;
using Status = RunStatus<Snapshot>;
} // namespace derivean::engine::planetRun
