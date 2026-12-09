#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransferTrial.hpp"
#include "post-impact-covered-melt/schema/PostImpactCoveredMeltFlow.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::application {

[[nodiscard]] nlohmann::json readPlanetMeltTransferMcp(const simulation::postImpact::PostImpactMeltTransferTrial& trial);
[[nodiscard]] nlohmann::json readPlanetCoveredMeltMcp(const simulation::postImpact::PostImpactCoveredMeltFlow& flow);

} // namespace derivean::application
