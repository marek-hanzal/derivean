#pragma once

#include "planet-event/schema/PlanetEvent.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstdint>
#include <nlohmann/json_fwd.hpp>
#include <span>

namespace derivean::application {

[[nodiscard]] nlohmann::json readPlanetEventsMcp(std::span<const engine::planetEvent::PlanetEvent> events,
                                                 std::uint64_t impactSeed, std::uint64_t worldRunIdentifier,
                                                 std::uint64_t snapshotRevision,
                                                 const simulation::time::SimulationClock& observedClock,
                                                 double minimumDisplacementMeters,
                                                 std::optional<engine::planetEvent::PlanetEventKind> kind);

} // namespace derivean::application
