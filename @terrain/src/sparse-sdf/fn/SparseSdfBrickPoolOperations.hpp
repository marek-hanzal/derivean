#pragma once

#include "predictive-streaming/schema/PredictiveStreamingMotion.hpp"
#include "sparse-sdf/fn/ManageSparseSdfBrickQuarantine.hpp"
#include "sparse-sdf/schema/ColumnContextClipmapState.hpp"
#include "sparse-sdf/schema/SparseSdfBrickBakeJob.hpp"
#include "sparse-sdf/schema/SparseSdfBrickPoolState.hpp"
#include "sparse-sdf/schema/SparseSdfIndirectionUpdate.hpp"

#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::terrain {
namespace meso_evolution {
class LiveMesoSurfaceTilePool;
} // namespace meso_evolution

namespace sparseSdf {

void resetSparseSdfBrickPool(SparseSdfBrickPoolState& poolState);

// Releases quarantined slots older than 3 frames back into the free-list, plans newly entered/dirty toroidal bricks
// across all 4 cascaded rings, culls air/buried interior BEFORE slot allocation, prioritizes forward velocity+view
// bricks under contested progressive budgets while protecting the player-feet safety bubble, and emits indirection
// updates and brick bake jobs respecting the deterministic per-frame budget.
void planSparseSdfFrameBrickStreaming(
    SparseSdfBrickPoolState& poolState, glm::vec3 observerChartMeters, float groundElevationUnderObserverMeters,
    const ColumnContextClipmapState& clipmapState, std::uint64_t currentFrameNumber, bool forceFullRebuild,
    bool allowProgressiveStreaming, std::vector<SparseSdfIndirectionUpdate>& indirectionUpdatesOut,
    std::vector<SparseSdfBrickBakeJob>& bakeJobsOut,
    const meso_evolution::LiveMesoSurfaceTilePool* liveMesoSurfaceTilePool = nullptr,
    const engine::predictiveStreaming::PredictiveStreamingMotion* streamingMotion = nullptr);

} // namespace sparseSdf
} // namespace derivean::terrain
