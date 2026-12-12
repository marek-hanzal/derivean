#pragma once

#include "world-flux/fn/ReconcileFaces.hpp"

namespace derivean::world::flux {

using ResolvedFaces = std::vector<std::pair<DirectedFace, FaceProposal>>;

[[nodiscard]] std::optional<ResolvedFaces> disjointFaces(const MaterialInventory& inventory,
                                                         std::span<const FaceProposal> proposals);

} // namespace derivean::world::flux
