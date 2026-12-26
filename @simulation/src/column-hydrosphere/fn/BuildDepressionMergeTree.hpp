#pragma once

#include "column-hydrosphere/schema/DepressionMergeTree.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <cstdint>
#include <span>

namespace derivean::simulation::columnHydrosphere {

// Builds the exact deterministic lower-star spherical Voronoi depression merge tree over unloadedBedrockElevationMeters
// (Barnes, Callaghan & Wickert 2020, Earth Surf. Dynam. 8, 431-445). Uses strict total ordering
// (elevationMeters, cellIndex) and minimumElevationMeters-anchored moments so flat plateaus and multi-way saddles
// resolve with zero cancellation, zero cycles, and bitwise determinism. When allowedCellMask is non-empty, cells with
// allowedCellMask[cellIndex] == 0U (e.g. molten or superheated boiling pits) are excluded from holding or routing
// liquid water while preserving unloadedElevationMeters for planetary isostatic datum closure.
// Populates treeOut in place using thread-local build scratch buffers to avoid per-step heap allocation churn.
void buildDepressionMergeTreeInto(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                  std::span<const double> unloadedBedrockElevationMeters,
                                  std::span<const std::uint8_t> allowedCellMask, DepressionMergeTree& treeOut);

[[nodiscard]] DepressionMergeTree buildDepressionMergeTree(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                                           std::span<const double> unloadedBedrockElevationMeters,
                                                           std::span<const std::uint8_t> allowedCellMask = {});

} // namespace derivean::simulation::columnHydrosphere
