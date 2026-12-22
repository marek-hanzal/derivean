#pragma once

#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <memory>

namespace derivean::application {

struct PlanetSurfaceFlowSession {
    // Declared before catchUpWorker so the worker stops before store and workQueue are destroyed.
    std::unique_ptr<engine::surfaceFlowPatch::PersistentSurfaceFlowStore> store;
    std::unique_ptr<core::WorkQueue> workQueue;
    std::unique_ptr<engine::surfaceFlowPatch::SurfaceFlowTileCatchUpWorker> catchUpWorker;
    double lastStepMilliseconds = 0.0;
};

} // namespace derivean::application
