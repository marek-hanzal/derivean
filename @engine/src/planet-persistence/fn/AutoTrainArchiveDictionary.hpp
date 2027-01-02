#pragma once

#include "planet-persistence/schema/CapturedPlanetCheckpoint.hpp"
#include "planet-persistence/service/ZstdDictionaryCodec.hpp"
#include "planet-run/schema/Configuration.hpp"
#include "planet-run/schema/Snapshot.hpp"

#include <cstdint>
#include <expected>
#include <memory>
#include <string>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::planetPersistence {

struct AutoTrainedCheckpointResult {
    CapturedPlanetCheckpoint capturedCheckpoint{};
    std::shared_ptr<const ZstdDictionaryCodec> selectedDictionary{};
};

// Serializes the first checkpoint of an archive, evaluates a deterministically trained Zstandard dictionary against
// raw Zstandard, and selects dictionary compression only when it shrinks archive output.
[[nodiscard]] std::expected<AutoTrainedCheckpointResult, std::string> captureFirstCheckpointWithOptionalDictionary(
    const planetRun::Configuration& configuration, const planetRun::Snapshot& snapshot,
    std::uint64_t checkpointIntervalMegayears, int compressionLevel, core::WorkQueue* workQueue);

} // namespace derivean::engine::planetPersistence
