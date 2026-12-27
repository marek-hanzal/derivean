#pragma once

#include "planet-run/schema/PlanetRunHistory.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include "sample-time/schema/SampleTime.hpp"

#include <cstddef>
#include <cstdint>
#include <memory>
#include <optional>
#include <stop_token>

namespace derivean::engine::planetRun {

struct RunControllerControlState {
    std::shared_ptr<PlanetRunHistory> activeRunHistory{};
    std::uint64_t publishSequence = 0U;
    std::size_t activeLiveCommitGuards = 0U;
    std::stop_source cancellation;
    std::optional<simulation::time::ExactSeconds> dayDuration;
    std::optional<simulation::time::TimeMode> requestedMode;
    bool computing = false;
    bool closing = false;
};

} // namespace derivean::engine::planetRun
