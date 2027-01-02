#pragma once

#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>
#include <expected>
#include <memory>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

struct DecodedCheckpointState {
    planetRun::Configuration configuration{};
    std::shared_ptr<const planetRun::Snapshot> snapshot{};
    double deserializeMilliseconds = 0.0;
    double gridAcquireMilliseconds = 0.0;
    double validateMilliseconds = 0.0;
};

// Serializes the complete canonical physical state required for bitwise-identical simulation continuation.
[[nodiscard]] std::expected<std::vector<std::uint8_t>, std::string> serializeCheckpointPayload(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot);

// Deserializes and validates a complete canonical checkpoint payload, reattaching the shared VoronoiSphereGrid.
[[nodiscard]] std::expected<DecodedCheckpointState, std::string> deserializeCheckpointPayload(
    std::span<const std::uint8_t> uncompressedBytes, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::planetPersistence
