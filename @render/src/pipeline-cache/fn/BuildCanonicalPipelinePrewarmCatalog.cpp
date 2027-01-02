#include "pipeline-cache/fn/BuildCanonicalPipelinePrewarmCatalog.hpp"

#include "device/service/GraphicsDevice.hpp"
#include "pipeline-cache/fn/BuildCanonicalComputePrewarmCatalog.hpp"
#include "pipeline-cache/fn/BuildCanonicalGraphicsPrewarmCatalog.hpp"

#include <algorithm>

namespace derivean::render::pipelineCache {

std::vector<PipelinePrewarmTask> buildCanonicalPipelinePrewarmCatalog(const device::GraphicsDevice& graphicsDevice) {
    std::vector<PipelinePrewarmTask> tasks;
    tasks.reserve(96U);
    appendCanonicalComputePipelinePrewarmTasks(tasks);
    appendCanonicalGraphicsPipelinePrewarmTasks(graphicsDevice.swapchainFormat(), tasks);

    const BinaryPipelineCache& persistentCache = graphicsDevice.binaryPipelineCache();
    for (PipelinePrewarmTask& task : tasks) {
        task.estimatedDurationMicroseconds = persistentCache.lookupHistoricalDurationMicroseconds(
            task.pipelineKind, task.pipelineIdentifierHash64, task.colorTargetFormat);
    }

    // Order by priority tier ascending, then Longest Processing Time (LPT) first using persisted compile timings
    // to minimize parallel makespan tail latency across core::WorkQueue worker threads.
    std::ranges::stable_sort(tasks, [](const PipelinePrewarmTask& left, const PipelinePrewarmTask& right) noexcept {
        if (left.priorityTier != right.priorityTier) {
            return left.priorityTier < right.priorityTier;
        }
        return left.estimatedDurationMicroseconds > right.estimatedDurationMicroseconds;
    });
    return tasks;
}

} // namespace derivean::render::pipelineCache
