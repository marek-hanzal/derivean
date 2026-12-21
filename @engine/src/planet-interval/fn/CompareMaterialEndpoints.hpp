#pragma once

#include "planet-columns/schema/PlanetColumnBalance.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-interval/schema/EndpointBalance.hpp"

#include <optional>

namespace derivean::engine::planetInterval {

[[nodiscard]] EndpointBalance compareMaterialEndpointsFromBalances(
    const simulation::planetColumns::PlanetColumnBalance& beforeBalance,
    const simulation::planetColumns::PlanetColumnBalance& afterBalance);

[[nodiscard]] std::optional<EndpointBalance> compareMaterialEndpoints(
    const simulation::planetColumns::PlanetColumns& before, const simulation::planetColumns::PlanetColumns& after);

} // namespace derivean::engine::planetInterval
