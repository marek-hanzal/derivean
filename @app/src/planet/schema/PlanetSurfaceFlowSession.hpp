#pragma once

#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "surface-flow-patch/service/SurfaceFlowTileCatchUpWorker.hpp"

#include <memory>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::application {

struct PlanetSurfaceFlowSession {
    // Declared before catchUpWorker so the worker stops before store and workQueue are destroyed.
    std::unique_ptr<engine::surfaceFlowPatch::PersistentSurfaceFlowStore> store;
    std::shared_ptr<core::WorkQueue> workQueue;
    std::unique_ptr<engine::surfaceFlowPatch::SurfaceFlowTileCatchUpWorker> catchUpWorker;
    double lastStepMilliseconds = 0.0;
};

} // namespace derivean::application
