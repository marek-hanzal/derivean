#pragma once

#include "pipeline-cache/schema/BinaryPipelineCacheEntryRecord.hpp"
#include "pipeline-cache/schema/BinaryPipelineCacheLoadStatus.hpp"
#include "pipeline-cache/schema/PipelineCacheEnvironmentFingerprint.hpp"

#include <cstdint>
#include <span>
#include <string>
#include <vector>

namespace derivean::render::pipelineCache {

struct DeserializedBinaryPipelineCache {
    BinaryPipelineCacheLoadStatus status = BinaryPipelineCacheLoadStatus::CorruptRecovered;
    PipelineCacheEnvironmentFingerprint environmentFingerprint{};
    std::vector<BinaryPipelineCacheEntryRecord> entries;
    std::string diagnosticMessage;
};

[[nodiscard]] std::vector<std::uint8_t> serializeBinaryPipelineCache(
    const PipelineCacheEnvironmentFingerprint& fingerprint, std::span<const BinaryPipelineCacheEntryRecord> entries);

[[nodiscard]] DeserializedBinaryPipelineCache deserializeBinaryPipelineCache(
    std::span<const std::uint8_t> bytes, const PipelineCacheEnvironmentFingerprint& expectedFingerprint);

} // namespace derivean::render::pipelineCache
