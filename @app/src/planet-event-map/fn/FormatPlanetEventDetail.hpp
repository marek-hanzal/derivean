#pragma once

#include "planet-event/schema/PlanetEvent.hpp"

#include <string>

namespace derivean::application {

[[nodiscard]] std::string formatPlanetEventDetail(const engine::planetEvent::PlanetEvent& event);

} // namespace derivean::application
