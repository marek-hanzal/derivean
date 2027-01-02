#pragma once

#include "pipeline-cache/schema/PipelinePrewarmTask.hpp"

#include <SDL3/SDL_gpu.h>
#include <vector>

namespace derivean::render::pipelineCache {

void appendCanonicalGraphicsPipelinePrewarmTasks(SDL_GPUTextureFormat swapchainFormat,
                                                 std::vector<PipelinePrewarmTask>& tasksOut);

} // namespace derivean::render::pipelineCache
