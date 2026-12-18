#pragma once

#include "surface-flow-patch/schema/SurfaceFlowSeamFluxRecord.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamKey.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowTileKey.hpp"

#include <cstdint>
#include <map>
#include <set>

namespace derivean::engine::surfaceFlowPatch {

// Deferred outer-seam obligation tracking and per-receiver physical application watermarks carried across
// private background catch-up, domain archives, and atomic commits into PersistentSurfaceFlowStore.
struct SurfaceFlowSeamObligationState {
    std::set<WorldSurfaceFlowSeamKey> deferredOuterSeamKeys{};
    std::map<WorldSurfaceFlowSeamKey, std::uint64_t> seamFirstMandatorySubsteps{};
    std::map<WorldSurfaceFlowSeamKey, std::uint8_t> seamPendingReceiverMasks{};
    std::map<SurfaceFlowSeamApplicationKey, std::uint64_t> seamLastPhysicallyAppliedSubsteps{};
    std::map<WorldSurfaceFlowTileKey, std::uint64_t> tileLastKnownCompletedSubsteps{};
};

} // namespace derivean::engine::surfaceFlowPatch
