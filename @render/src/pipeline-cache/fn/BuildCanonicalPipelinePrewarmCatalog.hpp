#pragma once

#include "pipeline-cache/schema/PipelinePrewarmTask.hpp"

#include <vector>

namespace derivean::render::device {
class GraphicsDevice;
}

namespace derivean::render::pipelineCache {

[[nodiscard]] std::vector<PipelinePrewarmTask> buildCanonicalPipelinePrewarmCatalog(
    const device::GraphicsDevice& graphicsDevice);

} // namespace derivean::render::pipelineCache
