#pragma once
#include "flight-coverage/schema/CoverageGrid.hpp"
#include "flight-coverage/schema/ProjectedRegion.hpp"
#include "flight-coverage/schema/ProjectedTriangle.hpp"
#include "material-geometry/schema/SpaceBox.hpp"
#include "voxel-render/schema/FlightPassCamera.hpp"
#include "voxel-render/schema/FlightTerrain.hpp"
#include <expected>
#include <optional>
#include <string>

namespace derivean::render::flightCoverage {
[[nodiscard]] std::optional<engine::camera::FlightViewport> projectBox(const engine::camera::FlightViewport& viewport,
                                                                       const FlightPassCamera& camera,
                                                                       world::SpaceBox relative);
[[nodiscard]] std::expected<void, std::string> projectCoverage(CoverageGrid& grid, const FlightTerrain& terrain,
                                                               std::vector<ProjectedRegion>& regions,
                                                               std::vector<ProjectedTriangle>& triangles);
[[nodiscard]] std::expected<void, std::string> excludeNative(CoverageGrid& grid, const FlightTerrain& terrain);
void excludeBounds(CoverageGrid& grid, engine::camera::FlightViewport bounds);
void applyExclusions(CoverageGrid& grid, bool native);
} // namespace derivean::render::flightCoverage
