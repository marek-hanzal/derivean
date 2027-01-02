#pragma once

#include "terrain-archetypes/schema/ArchetypeCompositeSample.hpp"
#include "terrain-archetypes/schema/ArchetypeDebugSettings.hpp"
#include "terrain-archetypes/schema/ArchetypeLodContext.hpp"
#include "terrain-archetypes/schema/LiveArchetypeEvents.hpp"
#include "terrain-archetypes/schema/WorldArchetypeContext.hpp"
#include "vector/schema/Vector3Double.hpp"

#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::terrainArchetypes {

// Top-level Compose entry point executing the 4-layer archetype hierarchy (World -> Region -> Local -> Micro) with
// bitwise determinism across threads and live debug toggles.
[[nodiscard]] ArchetypeCompositeSample evaluateArchetypeHierarchy(const core::Vector3Double& queryPositionMeters,
                                                                  const WorldArchetypeContext& worldContext,
                                                                  const LiveArchetypeEvents& liveEvents = {},
                                                                  const ArchetypeLodContext& lodContext = {},
                                                                  const ArchetypeDebugSettings& debugSettings = {});

// Batch Compose helper executing over parallel query positions and column contexts with optional WorkQueue (1T == NT).
[[nodiscard]] std::vector<ArchetypeCompositeSample> evaluateArchetypeHierarchyBatch(
    std::span<const core::Vector3Double> queryPositionsMeters, std::span<const WorldArchetypeContext> worldContexts,
    const LiveArchetypeEvents& liveEvents = {}, const ArchetypeLodContext& lodContext = {},
    const ArchetypeDebugSettings& debugSettings = {}, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::terrainArchetypes
