#pragma once

#include "surface-flow-patch/schema/CoupledSurfaceFlowDomainLayout.hpp"
#include "surface-flow-patch/schema/LocalAstronomicalTidalForcing.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PersistentSurfaceFlowStore.hpp"
#include "time/schema/SimulationClock.hpp"

#include <expected>
#include <span>
#include <string>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::surfaceFlowPatch {

// Computes the unit tangent vector pointing from firstCell toward secondCell along a shared seam edge,
// supporting both same-face seams and rotated cross-cube-face seams cleanly.
[[nodiscard]] glm::dvec3 computeSeamEdgeUnitTangent(const WorldSurfaceFlowSeamDescriptor& descriptor,
                                                    glm::dvec3 firstCellDirectionUnit,
                                                    glm::dvec3 secondCellDirectionUnit) noexcept;

// Initializes physical seam edge discharges [m^2/s] from global planetary tangent velocity and Laplace tidal forcing.
void initializeCoupledSeamDischarges(const LocalSurfaceFlowPatch& firstTile, const LocalSurfaceFlowPatch& secondTile,
                                     const WorldSurfaceFlowSeamDescriptor& descriptor,
                                     const LocalAstronomicalTidalForcing& forcing, std::vector<double>& dischargesOut);

// Appends finite-volume seam edges connecting firstTile and secondTile along descriptor into graph.
void appendCoupledSeamEdges(const LocalSurfaceFlowPatch& firstTile, const LocalSurfaceFlowPatch& secondTile,
                            std::size_t firstTileCellOffset, std::size_t secondTileCellOffset,
                            const WorldSurfaceFlowSeamDescriptor& descriptor,
                            simulation::surfaceFlow::SurfaceFlowGraph& graph);

// Returns true iff firstTile and secondTile share a permeable wet border seam (neither impermeable nor dry dike).
[[nodiscard]] bool tilesSharePermeableWetSeam(const LocalSurfaceFlowPatch& firstTile,
                                              const LocalSurfaceFlowPatch& secondTile) noexcept;

// Partitions coupledTiles into sorted permeable wet-seam connected components so tiles separated by
// impermeable borders or dry solid rock walls evolve independently with exact 0.000000 m cross-barrier isolation.
[[nodiscard]] std::vector<std::vector<LocalSurfaceFlowPatch*>> partitionPermeableConnectedComponents(
    std::span<LocalSurfaceFlowPatch* const> coupledTiles);

// Assembles (or reuses cached) finite-volume SurfaceFlowGraph and CoupledSurfaceFlowDomainLayout for a sorted
// group of synchronized canonical tiles (including rotated cube-face seams), and packs store.coupledStateBuffer
// and store.coupledSkinTemperaturesBuffer with exact persisted or physically initialized seam discharges.
[[nodiscard]] std::expected<void, std::string> assembleCoupledSurfaceFlowDomain(
    PersistentSurfaceFlowStore& store, std::span<LocalSurfaceFlowPatch* const> coupledTiles,
    const simulation::time::SimulationClock& initialClock, core::WorkQueue* workQueue = nullptr);

} // namespace derivean::engine::surfaceFlowPatch
