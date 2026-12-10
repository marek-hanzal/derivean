#pragma once

#include "planet-event/schema/PlanetEvent.hpp"

#include <span>
#include <vector>

namespace derivean::engine::planetEvent {

[[nodiscard]] std::string_view planetEventKindName(PlanetEventKind kind) noexcept;
[[nodiscard]] std::optional<PlanetEventKind> parsePlanetEventKind(std::string_view name) noexcept;

// The map uses the shared voxel surface. Analysis can query sub-voxel physical displacement.
[[nodiscard]] std::vector<const PlanetEvent*> queryPlanetEvents(std::span<const PlanetEvent> events,
                                                                double minimumDisplacementMeters,
                                                                std::optional<PlanetEventKind> kind,
                                                                bool useSurfaceVoxelStep);

} // namespace derivean::engine::planetEvent
