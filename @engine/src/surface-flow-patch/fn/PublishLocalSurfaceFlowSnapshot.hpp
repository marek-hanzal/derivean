#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-relief/schema/LocalSurfaceFlowSnapshot.hpp"

#include <cstdint>
#include <memory>

namespace derivean::engine::surfaceFlowPatch {

// Publishes an immutable LocalSurfaceFlowSnapshot from the patch's authoritative solver state.
// When explicitPatchRevision is nonzero, assigns that globally monotonic revision to both patch and snapshot.
[[nodiscard]] std::shared_ptr<const surfaceExplorer::LocalSurfaceFlowSnapshot> publishLocalSurfaceFlowSnapshot(
    LocalSurfaceFlowPatch& patch, std::uint64_t explicitPatchRevision = 0U);

} // namespace derivean::engine::surfaceFlowPatch
