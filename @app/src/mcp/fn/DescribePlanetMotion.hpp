#pragma once
#include <cstddef>
#include <nlohmann/json_fwd.hpp>
#include <string_view>

namespace derivean::engine::planetRun {
struct Snapshot;
}

namespace derivean::application {
[[nodiscard]] nlohmann::json unavailableDiagnostic(std::string_view reason);
[[nodiscard]] nlohmann::json describeInstantMotion(const engine::planetRun::Snapshot& snapshot);
[[nodiscard]] nlohmann::json describeIntervalMotion(const engine::planetRun::Snapshot& snapshot);
[[nodiscard]] nlohmann::json describeOwnerWork(const engine::planetRun::Snapshot& snapshot, std::size_t point);
} // namespace derivean::application
