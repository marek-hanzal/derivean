#pragma once
#include "planet-interval/schema/Revision.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/PlanetRunHistory.hpp"
#include <memory>
#include <optional>
#include <string>

namespace derivean::engine::planetRun {
enum class Phase { empty, initializing, running, pauseRequested, paused, failed };

[[nodiscard]] constexpr bool isActivePlanetRunPhase(Phase phase) noexcept {
    return phase == Phase::running || phase == Phase::pauseRequested;
}

template <class State> struct RunStatus {
    std::uint64_t runIdentity = 0;
    Configuration configuration{};
    std::uint64_t targetStep = 0;
    Phase phase = Phase::empty;
    std::string error;
    std::shared_ptr<const State> snapshot;
    std::optional<planetInterval::Revision> origin = {};
    HistoryView history{};
};
} // namespace derivean::engine::planetRun
