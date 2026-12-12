#pragma once

#include "world-flux/schema/FaceSettlement.hpp"
#include "world-material/schema/MaterialInventory.hpp"

#include <optional>
#include <span>

namespace derivean::world {

// Resolve all outgoing demand against one immutable interval boundary.
[[nodiscard]] std::optional<FaceSettlement> reconcileFaces(const MaterialInventory& inventory,
                                                           const FaceContinuation& continuation,
                                                           std::span<const FaceProposal> proposals);

// Apply inside the enclosing tick. The caller supplies the version and time guard.
[[nodiscard]] bool applyFaceTransfers(MaterialInventory& candidate, std::span<const FaceProposal> proposals);

} // namespace derivean::world
