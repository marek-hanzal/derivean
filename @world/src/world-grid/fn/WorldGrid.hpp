#pragma once

#include "world-grid/schema/WorldGrid.hpp"

#include <memory>
#include <span>

namespace derivean::world {

[[nodiscard]] std::shared_ptr<const WorldGrid> buildWorldGrid(std::uint32_t panelWidth,
                                                              std::span<const double> sphericalRadiiMeters,
                                                              double planetRadiusMeters);
// Returns totalCellCount for an invalid direction.
[[nodiscard]] std::uint32_t locateSurfaceCell(const WorldGrid& grid, Vector3Double direction) noexcept;

} // namespace derivean::world
