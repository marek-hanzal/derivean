#include "terrain-archetypes/fn/EvaluateArchetypeHierarchy.hpp"

#include "terrain-archetypes/fn/BuildWorldArchetypeContext.hpp"
#include "terrain-archetypes/fn/EvaluateLocalFeatureArchetype.hpp"
#include "terrain-archetypes/fn/EvaluateRegionalArchetype.hpp"

#include "work-queue/service/WorkQueue.hpp"
#include <algorithm>
#include <cstddef>

namespace derivean::engine::terrainArchetypes {

ArchetypeCompositeSample evaluateArchetypeHierarchy(const core::Vector3Double& queryPositionMeters,
                                                    const WorldArchetypeContext& worldContext,
                                                    const LiveArchetypeEvents& liveEvents,
                                                    const ArchetypeLodContext& lodContext,
                                                    const ArchetypeDebugSettings& debugSettings) {
    const WorldArchetypeContext effectiveContext =
        debugSettings.enableWorldLayer ? applyLiveArchetypeEvents(worldContext, liveEvents) : worldContext;
    const RegionalArchetypeWeights regionalWeights = evaluateRegionalArchetype(effectiveContext, debugSettings);
    const LocalFeatureArchetypeResult localFeature = evaluateLocalFeatureArchetype(
        queryPositionMeters, effectiveContext, regionalWeights, lodContext, debugSettings);

    return ArchetypeCompositeSample{
        .regionalWeights = regionalWeights,
        .volume = localFeature.volume,
        .fluid = localFeature.fluid,
    };
}

std::vector<ArchetypeCompositeSample> evaluateArchetypeHierarchyBatch(
    std::span<const core::Vector3Double> queryPositionsMeters, std::span<const WorldArchetypeContext> worldContexts,
    const LiveArchetypeEvents& liveEvents, const ArchetypeLodContext& lodContext,
    const ArchetypeDebugSettings& debugSettings, core::WorkQueue* workQueue) {
    const std::size_t sampleCount = std::min(queryPositionsMeters.size(), worldContexts.size());
    std::vector<ArchetypeCompositeSample> results(sampleCount);
    if (sampleCount == 0U) {
        return results;
    }

    const auto evaluateSlot = [&](std::size_t sampleIndex) {
        results[sampleIndex] = evaluateArchetypeHierarchy(queryPositionsMeters[sampleIndex], worldContexts[sampleIndex],
                                                          liveEvents, lodContext, debugSettings);
    };

    if (workQueue != nullptr) {
        workQueue->runBatch(sampleCount, evaluateSlot);
    } else {
        for (std::size_t sampleIndex = 0U; sampleIndex < sampleCount; ++sampleIndex) {
            evaluateSlot(sampleIndex);
        }
    }
    return results;
}

} // namespace derivean::engine::terrainArchetypes
