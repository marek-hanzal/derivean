#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransfer.hpp"
#include "post-impact-melt-transfer/schema/PostImpactMeltTransferGeometry.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

// Equal free-surface pressures, fully wet, fixed geometry, released from rest. Sample the isolated face from that origin.
[[nodiscard]] std::optional<PostImpactMeltTransfer> samplePostImpactMeltTransfer(
    const PostImpactMeltTransferGeometry& geometry, double initialHeadDifferenceMeters, double elapsedSeconds) noexcept;

} // namespace derivean::simulation::postImpact
