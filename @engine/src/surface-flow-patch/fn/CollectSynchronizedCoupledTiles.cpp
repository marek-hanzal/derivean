#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(PersistentSurfaceFlowStore& store,
                                                                        LocalSurfaceFlowPatch& activePatch,
                                                                        core::WorkQueue* workQueue) {
    std::vector<LocalSurfaceFlowPatch*> group;
    if (!activePatch.hasActiveMobileFlow || !activePatch.usesCubeFaceLattice || !activePatch.sharedGraph) {
        group.push_back(&activePatch);
        return group;
    }

    const auto domainKeys = resolveCanonicalDomainTileKeys(activePatch.tileKey, activePatch.planetRadiusMeters);
    group.reserve(domainKeys.size());
    for (const auto& memberKey : domainKeys) {
        const auto iterator = store.tiles.find(memberKey);
        if (iterator == store.tiles.end()) {
            continue;
        }
        auto& candidate = iterator->second.patch;
        if (!candidate.hasActiveMobileFlow || !candidate.usesCubeFaceLattice || !candidate.sharedGraph ||
            candidate.gridSideCells != activePatch.gridSideCells ||
            candidate.completedCanonicalSubsteps != activePatch.completedCanonicalSubsteps ||
            std::abs(candidate.localElapsedSeconds - activePatch.localElapsedSeconds) > 1.0e-9) {
            continue;
        }
        group.push_back(&candidate);
    }
    if (group.empty()) {
        group.push_back(&activePatch);
    }
    std::ranges::sort(group, [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
        return first->tileKey < second->tileKey;
    });
    expandCoupledWavefrontGroup(store, group, workQueue);
    return group;
}

} // namespace derivean::engine::surfaceFlowPatch
