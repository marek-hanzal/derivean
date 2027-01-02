#pragma once

#include "pipeline-cache/schema/BinaryPipelineCacheEntryRecord.hpp"

#include <cstdint>
#include <functional>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::pipelineCache {

struct PipelinePrewarmTask {
    CachedPipelineKind pipelineKind = CachedPipelineKind::Unknown;
    std::uint64_t pipelineIdentifierHash64 = 0U;
    std::uint32_t colorTargetFormat = 0U;
    std::uint32_t priorityTier = 0U;
    std::uint64_t estimatedDurationMicroseconds = 0U;
    std::function<bool(const device::GraphicsDevice&)> compileTask;
};

} // namespace derivean::render::pipelineCache
