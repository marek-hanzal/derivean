#pragma once

#include "post-impact-covered-melt/schema/PostImpactCoveredMeltFlow.hpp"

#include <optional>

namespace derivean::simulation::postImpact {

// A positive mass fraction prepares the first cell with extra liquid taken from the second.
[[nodiscard]] std::optional<PostImpactCoveredMeltFlow> startPostImpactCoveredMeltFlow(
    const PostImpactCoveredMeltLayer& layer, double preparedFirstCellMassFraction) noexcept;
[[nodiscard]] bool advancePostImpactCoveredMeltFlow(PostImpactCoveredMeltFlow& flow, double seconds) noexcept;

} // namespace derivean::simulation::postImpact
