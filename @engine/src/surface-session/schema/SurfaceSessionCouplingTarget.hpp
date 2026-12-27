#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-player-collision/service/SurfacePlayerCollision.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <memory>

namespace derivean::engine::surfaceSession {

// Non-owning engine-layer binding of the active 3D surface state manipulated by live hazard coupling.
struct SurfaceSessionCouplingTarget {
    std::shared_ptr<const surfaceExplorer::SurfaceRelief>* relief = nullptr;
    surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    bool* hasActiveSurfaceFlow = nullptr;
    surfaceExplorer::SurfacePlayerCollision* surfaceCollision = nullptr;
    surfaceFlowPatch::PersistentSurfaceFlowStore* surfaceFlowStore = nullptr;
    core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::surfaceSession
