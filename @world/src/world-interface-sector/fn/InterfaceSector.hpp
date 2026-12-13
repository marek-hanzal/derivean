#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-interface-sector/schema/InterfacePosition.hpp"
#include "world-interface-sector/schema/InterfaceSector.hpp"

#include <optional>

namespace derivean::world {

// Sides 0/1 and 2/3 are the low/high faces of each panel tangent. All measures use the reference sphere.
[[nodiscard]] std::optional<InterfaceSector> interfaceSector(const WorldGrid& grid, std::uint32_t cellIndex,
                                                             unsigned side) noexcept;

// The caller selects the closed column, so a shared edge can be queried from either panel.
// The lowest side index owns diagonal ties, including side zero at the common apex.
[[nodiscard]] std::optional<InterfacePosition> interfacePosition(const WorldGrid& grid, std::uint32_t cellIndex,
                                                                 Vector3Double direction) noexcept;

// Unit ray through the midpoint of the parallel cut. Zero returns the tangent edge midpoint.
// Full area returns the same tangent rectangle centre for all four sides.
// An advance below the resolution of the projected ray may round back to the edge.
[[nodiscard]] std::optional<Vector3Double> interfaceDirection(const WorldGrid& grid, std::uint32_t cellIndex,
                                                              unsigned side, double coveredAreaSquareMeters) noexcept;

} // namespace derivean::world
