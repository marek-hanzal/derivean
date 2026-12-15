#pragma once
#include "planet-diagnostics/schema/PlanetMotion.hpp"
#include "planet-diagnostics/schema/PlanetWork.hpp"
#include "planet-motion/schema/MotionBalance.hpp"
#include "sample-time/schema/ExactSeconds.hpp"
#include <expected>
#include <string_view>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::engine::planetDiagnostics {
[[nodiscard]] std::expected<PlanetMotion, std::string_view> readPlanetMotion(const planetRun::Snapshot& snapshot);
[[nodiscard]] std::expected<simulation::time::ExactSeconds, std::string_view> readMotionDuration(
    const planetRun::Snapshot& snapshot);
[[nodiscard]] std::expected<simulation::motion::MotionBalance, std::string_view> readMotionBalance(
    const planetRun::Snapshot& snapshot);
[[nodiscard]] std::expected<simulation::motion::MotionWork, std::string_view> readOwnerWork(
    const planetRun::Snapshot& snapshot, std::size_t point);
[[nodiscard]] std::expected<PlanetWork, std::string_view> readPlanetWork(const planetRun::Snapshot& snapshot);
} // namespace derivean::engine::planetDiagnostics
