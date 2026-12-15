#pragma once
#include "flight-coverage/schema/CoverageTile.hpp"
#include "flight-coverage/schema/FlightCoverageBudget.hpp"
#include "flight-coverage/schema/FlightCoveragePlan.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "terrain-detail/schema/Triangle.hpp"
#include "terrain-selection/schema/Visibility.hpp"
#include "voxel-render/schema/FlightPassCamera.hpp"
#include <map>
#include <optional>

namespace derivean::render::flightCoverage {
using Viewport = engine::camera::FlightViewport;
using Tiles = std::map<std::size_t, CoverageTile>;

void extend(Viewport& area, Viewport crop);
void selectCoverage(const engine::terrainDetail::Triangle& triangle, const engine::terrainDetail::Visibility& projection,
                    FlightCoveragePlan& plan, Tiles& tiles, std::size_t limit);
[[nodiscard]] std::optional<Viewport> projectBox(const Viewport& viewport, const FlightPassCamera& camera,
                                                 world::SpaceBox relative);
} // namespace derivean::render::flightCoverage
