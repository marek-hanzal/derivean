#pragma once
#include "planet/map/schema/MapSurfaceTarget.hpp"
#include "planet/schema/PlanetFrame.hpp"

namespace derivean::application {
[[nodiscard]] std::expected<MapSurfaceTarget, std::string> requestMapSurfaceTarget(
    const PlanetFrame& displayed, const engine::planetRun::Status& current);

[[nodiscard]] std::expected<void, std::string> validateMapSurfaceTarget(const MapSurfaceTarget& target,
                                                                        const engine::planetRun::Status& current);
} // namespace derivean::application
