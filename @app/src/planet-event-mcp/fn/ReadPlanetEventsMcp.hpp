#pragma once

#include "planet-event/schema/PlanetEvent.hpp"

#include <cstdint>
#include <nlohmann/json_fwd.hpp>
#include <span>

namespace derivean::application {

[[nodiscard]] nlohmann::json readPlanetEventsMcp(std::span<const engine::planetEvent::PlanetEvent> events,
                                                 std::uint64_t impactSeed, double observedAtSeconds,
                                                 double minimumDisplacementMeters,
                                                 std::optional<engine::planetEvent::PlanetEventKind> kind);

} // namespace derivean::application
