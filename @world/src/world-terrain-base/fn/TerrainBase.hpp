#pragma once

#include "world-grid/fn/Panel.hpp"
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

// A failed projection returns surfaceCellCount(width) and leaves the coordinates unused.
[[nodiscard]] inline std::uint32_t locateTerrainPatch(std::uint32_t width, Vector3Double direction, double& across,
                                                      double& up) noexcept {
    const auto panel = dominantPanel(direction);
    const auto axes = frameAxes(panel);
    const double outward = projectAxis(direction, axes[2]);
    if (!width || !(outward > 0.) || !std::isfinite(computeVectorLengthSquared(direction))) {
        return surfaceCellCount(width);
    }
    // Locate the owner and its local coordinates in a single inverse projection, using
    // the same snapped cuts and closed last endpoint as locateSurfaceCell.
    const double horizontal = angularIndex(projectAxis(direction, axes[0]) / outward, width);
    const double vertical = angularIndex(projectAxis(direction, axes[1]) / outward, width);
    const auto column = std::min(static_cast<std::uint32_t>(horizontal), width - 1);
    const auto row = std::min(static_cast<std::uint32_t>(vertical), width - 1);
    across = horizontal - column;
    up = vertical - row;
    return surfaceIndex(width, panel, column, row);
}

[[nodiscard]] inline double interpolateTerrainCorners(const TerrainPatch& patch, double across, double up) noexcept {
    const auto& values = patch.cornerThicknessMeters;
    const double lower = values[0] + across * (values[1] - values[0]);
    const double upper = values[2] + across * (values[3] - values[2]);
    return lower + up * (upper - lower);
}

// Unit direction. Returns signed volume change per reference area and the owning surface cell.
[[nodiscard]] double terrainBaseThicknessMeters(const TerrainBase& base, Vector3Double direction,
                                                std::uint32_t& cellIndex) noexcept;

} // namespace derivean::world
