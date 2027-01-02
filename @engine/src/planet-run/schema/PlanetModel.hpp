#pragma once
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"
#include "sample-time/schema/PreparedSample.hpp"
#include <expected>
#include <memory>
#include <stop_token>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetRun {
struct PlanetRunHistory;

struct PlanetModel {
    using Snapshot = planetRun::Snapshot;
    using Result = std::expected<std::shared_ptr<const Snapshot>, std::string>;

    static Result initialize(Configuration configuration, std::uint64_t runIdentity, std::stop_token cancellation,
                             core::WorkQueue& queue);
    static Result advance(const Snapshot& base, const simulation::time::PreparedSample& prepared,
                          core::WorkQueue& queue, std::stop_token cancellation = {},
                          PlanetRunHistory* runHistory = nullptr, std::uint64_t nextPublishSequence = 0U);
};

} // namespace derivean::engine::planetRun
