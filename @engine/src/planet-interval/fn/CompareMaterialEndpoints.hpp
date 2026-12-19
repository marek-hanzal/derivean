#pragma once

#include "planet-columns/schema/PlanetColumns.hpp"
#include "planet-interval/schema/EndpointBalance.hpp"

#include <optional>

namespace derivean::engine::planetInterval {

[[nodiscard]] std::optional<EndpointBalance> compareMaterialEndpoints(
    const simulation::planetColumns::PlanetColumns& before, const simulation::planetColumns::PlanetColumns& after);

} // namespace derivean::engine::planetInterval
