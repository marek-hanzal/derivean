#pragma once

#include "surface-explorer/schema/SurfaceExplorer.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-relief/schema/SurfaceRelief.hpp"

#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceSession {

// Non-owning engine-layer binding of the active 3D surface state manipulated by live hazard coupling.
struct SurfaceSessionCouplingTarget {
    std::shared_ptr<const surfaceExplorer::SurfaceRelief>* relief = nullptr;
    surfaceExplorer::SurfaceExplorer* explorer = nullptr;
    bool* hasActiveSurfaceFlow = nullptr;
    surfaceFlowPatch::PersistentSurfaceFlowStore* surfaceFlowStore = nullptr;
    core::WorkQueue* workQueue = nullptr;
};

} // namespace derivean::engine::surfaceSession
