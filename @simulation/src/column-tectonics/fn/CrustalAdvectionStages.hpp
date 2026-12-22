#pragma once

#include "column-tectonics/schema/CellAdvectionTransferTotals.hpp"
#include "column-tectonics/schema/CrustalAdvectionWorkspace.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

void prepareCrustalAdvectionEdges(const world::voronoiSphere::VoronoiSphereGrid& grid,
                                  std::span<const double> edgeNormalVelocityMetersPerSecond, double substepDuration,
                                  std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
                                  core::WorkQueue* workQueue);

[[nodiscard]] bool computeCrustalAdvectionFluxesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeRiftOpeningFactor, double substepDuration, double gravity, double felsicBuoyancyDensity,
    double felsicPotentialFactor, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue);

void computeCrustalAdvectionLimitersSubstep(const planetColumns::PlanetColumns& columns, bool hasAnyActiveOrogen,
                                            std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                            core::WorkQueue* workQueue);

[[nodiscard]] CellAdvectionTransferTotals gatherCellCrustalAdvectionTransfers(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t columnIndex,
    const CrustalAdvectionWorkspace& workspace, std::span<const double> edgeRiftOpeningFactor) noexcept;

void commitCrustalAdvectionSubstep(planetColumns::PlanetColumns& columns, std::span<const double> edgeRiftOpeningFactor,
                                   std::size_t cellChunkSize, const CrustalAdvectionWorkspace& workspace,
                                   core::WorkQueue* workQueue);

} // namespace derivean::simulation::columnTectonics::detail
