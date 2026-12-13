#pragma once

#include "world-grid/schema/WorldGrid.hpp"
#include "world-terrain-base/schema/TerrainBase.hpp"

#include <memory>
#include <optional>
#include <span>

namespace derivean::world {

struct TerrainStencil;

[[nodiscard]] std::shared_ptr<const TerrainStencil> buildTerrainStencil(const WorldGrid& grid);

// Use the immutable stencil of this grid. Empty displacements represent the reference sphere.
[[nodiscard]] std::optional<TerrainBase> buildTerrainBase(const WorldGrid& grid, const TerrainStencil& stencil,
                                                          std::span<const double> surfaceDisplacementsMeters);

// Unit direction. Returns signed volume change per reference area and the owning surface cell.
[[nodiscard]] double terrainBaseThicknessMeters(const TerrainBase& base, Vector3Double direction,
                                                std::uint32_t& cellIndex) noexcept;

} // namespace derivean::world
