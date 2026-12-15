#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <memory>

namespace derivean::engine::surfaceFlowPatch {

// Publishes an immutable LocalSurfaceFlowSnapshot from the patch's authoritative solver state.
[[nodiscard]] std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishLocalSurfaceFlowSnapshot(
    LocalSurfaceFlowPatch& patch);

} // namespace derivean::engine::surfaceFlowPatch
