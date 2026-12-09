#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransferGeometry.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

[[nodiscard]] std::optional<PostImpactMeltTransferGeometry> buildPostImpactMeltTransferGeometry();

} // namespace derivean::simulation::postImpact
