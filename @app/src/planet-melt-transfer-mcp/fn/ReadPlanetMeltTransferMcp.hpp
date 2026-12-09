#pragma once

#include "post-impact-melt-transfer/schema/PostImpactMeltTransferTrial.hpp"

#include <nlohmann/json_fwd.hpp>

namespace derivean::application {

[[nodiscard]] nlohmann::json readPlanetMeltTransferMcp(const simulation::postImpact::PostImpactMeltTransferTrial& trial);

} // namespace derivean::application
