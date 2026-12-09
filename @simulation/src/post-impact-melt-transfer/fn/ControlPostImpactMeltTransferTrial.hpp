#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransferTrial.hpp"

namespace derivean::simulation::postImpact {

[[nodiscard]] bool resetPostImpactMeltTransferTrial(PostImpactMeltTransferTrial& trial, bool raised) noexcept;
[[nodiscard]] bool advancePostImpactMeltTransferTrial(PostImpactMeltTransferTrial& trial, double seconds) noexcept;

} // namespace derivean::simulation::postImpact
