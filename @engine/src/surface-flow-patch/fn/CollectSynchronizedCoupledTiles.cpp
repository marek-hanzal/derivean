#include "surface-flow-patch/fn/StepCoupledSurfaceFlowTiles.hpp"

#include "surface-flow-patch/fn/InterDomainSeamFluxExchange.hpp"
#include "surface-flow-patch/fn/WorldSurfaceFlowDomain.hpp"

#include <algorithm>
#include <cmath>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {
namespace {

template <typename PatchPointerContainer>
void populateSynchronizedCoupledTileGroup(PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch,
                                          PatchPointerContainer& groupOut) {
    groupOut.clear();
    if (!activePatch.hasActiveMobileFlow || !activePatch.usesCubeFaceLattice || !activePatch.sharedGraph) {
        groupOut.push_back(&activePatch);
        return;
    }

    const FixedSurfaceFlowTileKeyBuffer domainKeys =
        resolveCanonicalDomainTileKeysFixed(activePatch.tileKey, activePatch.planetRadiusMeters);
    groupOut.reserve(domainKeys.count);
    for (const auto& memberKey : domainKeys.span()) {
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
        groupOut.push_back(&candidate);
    }
    if (groupOut.empty()) {
        groupOut.push_back(&activePatch);
    }
    std::ranges::sort(groupOut, [](const LocalSurfaceFlowPatch* first, const LocalSurfaceFlowPatch* second) noexcept {
        return first->tileKey < second->tileKey;
    });
}

} // namespace

void collectSynchronizedCoupledTileGroupInArena(PersistentSurfaceFlowStore& store, LocalSurfaceFlowPatch& activePatch,
                                                frameArena::ArenaVector<LocalSurfaceFlowPatch*>& groupOut,
                                                core::WorkQueue* workQueue) {
    populateSynchronizedCoupledTileGroup(store, activePatch, groupOut);
    if (activePatch.hasActiveMobileFlow && activePatch.usesCubeFaceLattice && activePatch.sharedGraph) {
        expandCoupledWavefrontGroupInArena(store, groupOut, workQueue);
    }
}

std::vector<LocalSurfaceFlowPatch*> collectSynchronizedCoupledTileGroup(PersistentSurfaceFlowStore& store,
                                                                        LocalSurfaceFlowPatch& activePatch,
                                                                        core::WorkQueue* workQueue) {
    std::vector<LocalSurfaceFlowPatch*> group;
    populateSynchronizedCoupledTileGroup(store, activePatch, group);
    if (activePatch.hasActiveMobileFlow && activePatch.usesCubeFaceLattice && activePatch.sharedGraph) {
        expandCoupledWavefrontGroup(store, group, workQueue);
    }
    return group;
}

} // namespace derivean::engine::surfaceFlowPatch
