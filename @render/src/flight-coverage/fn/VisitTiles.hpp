#pragma once
#include "flight-coverage/schema/CoverageGrid.hpp"
#include "flight-coverage/schema/ProjectedTriangle.hpp"
#include <span>

namespace derivean::render::flightCoverage {
void includeFootprint(engine::camera::FlightViewport& footprint, engine::camera::FlightViewport crop);
void selectTiles(CoverageGrid& grid, std::span<const ProjectedTriangle> triangles);
void bindRegions(CoverageGrid& grid, std::span<const ProjectedTriangle> triangles);
} // namespace derivean::render::flightCoverage
