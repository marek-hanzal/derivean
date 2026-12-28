#pragma once

#include "mesoscale-incision/schema/DifferentialIncisionTile.hpp"
#include "mesoscale-incision/schema/MesoscaleIncisionParameters.hpp"

namespace derivean::engine::mesoscaleIncision {

// Allocates and initializes a DifferentialIncisionTile with orthonormal spherical tangent framing.
[[nodiscard]] DifferentialIncisionTile createDifferentialIncisionTile(const MesoscaleIncisionParameters& parameters,
                                                                      const glm::dvec3& centerOriginDirection,
                                                                      const glm::dvec3& preferredEastDirection,
                                                                      double referenceDatumElevationMeters);

// Computes the exact planet-anchored Lagrangian origin direction for a tile grid node (rowIndex, columnIndex).
[[nodiscard]] glm::dvec3 computeTileNodeOriginDirection(const DifferentialIncisionTile& tile, std::uint32_t rowIndex,
                                                        std::uint32_t columnIndex, double planetRadiusMeters) noexcept;

// Executes the complete ~16 m stratified differential incision, hillslope/talus transport, and quasi-steady
// subsurface fluid table + seepage-face solver on a tile with deterministic 1T == NT WorkQueue execution and
// exact solid and fluid conservation accounting.
void solveMesoscaleIncisionTile(DifferentialIncisionTile& tile, const MesoscaleIncisionParameters& parameters);

} // namespace derivean::engine::mesoscaleIncision
