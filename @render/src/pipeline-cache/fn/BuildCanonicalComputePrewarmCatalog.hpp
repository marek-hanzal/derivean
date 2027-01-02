#pragma once

#include "pipeline-cache/schema/PipelinePrewarmTask.hpp"

#include <vector>

namespace derivean::render::pipelineCache {

void appendCanonicalComputePipelinePrewarmTasks(std::vector<PipelinePrewarmTask>& tasksOut);

} // namespace derivean::render::pipelineCache
