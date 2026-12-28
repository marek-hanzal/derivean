#pragma once

#include "column-tectonics/schema/CellAdvectionTransferTotals.hpp"
#include "column-tectonics/schema/ColumnSurfaceResurfacingOutput.hpp"
#include "column-tectonics/schema/ColumnTectonicsResult.hpp"
#include "column-tectonics/schema/CrustalAdvectionWorkspace.hpp"
#include "planet-chronology/constant/PlanetGenerationTime.hpp"
#include "planet-columns/fn/CompactColumnGridGeometry.hpp"
#include "planet-columns/schema/PlanetColumns.hpp"

#include <cstddef>
#include <cstdint>
#include <span>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::simulation::columnTectonics::detail {

struct CrustalAdvectionSubstepFlags {
    bool hasAnyActiveOrogen = false;
    bool hasAnySurfaceIron = false;
    bool hasAnyEdgeSubduction = false;
};

void prepareCrustalAdvectionEdges(const planetColumns::PlanetColumns& columns,
                                  std::span<const double> edgeNormalVelocityMetersPerSecond,
                                  std::span<const double> edgeRiftOpeningFactor,
                                  std::span<const double> edgeConvergenceMetersPerSecond,
                                  std::span<const double> edgeYieldFraction, double substepDuration,
                                  std::size_t edgeChunkSize, CrustalAdvectionWorkspace& workspace,
                                  core::WorkQueue* workQueue);

[[nodiscard]] CrustalAdvectionSubstepFlags computeCrustalAdvectionFluxesSubstep(
    const planetColumns::PlanetColumns& columns, const planetColumns::CompactColumnGridGeometry& compactGeometry,
    std::span<const double> edgeRiftOpeningFactor, double substepDuration, double gravity, double felsicBuoyancyDensity,
    double felsicPotentialFactor, std::size_t cellChunkSize, std::size_t edgeChunkSize,
    CrustalAdvectionWorkspace& workspace, core::WorkQueue* workQueue,
    double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

[[nodiscard]] std::uint8_t computeCrustalAdvectionLimitersSubstep(const planetColumns::PlanetColumns& columns,
                                                                  const CrustalAdvectionSubstepFlags& substepFlags,
                                                                  std::size_t cellChunkSize,
                                                                  CrustalAdvectionWorkspace& workspace,
                                                                  core::WorkQueue* workQueue,
                                                                  std::uint8_t candidateLithologyMask = 0xFFU);

[[nodiscard]] CellAdvectionTransferTotals gatherCellCrustalAdvectionTransfers(
    const world::voronoiSphere::VoronoiSphereGrid& grid, std::uint32_t columnIndex,
    const CrustalAdvectionWorkspace& workspace, const CrustalAdvectionSubstepFlags& substepFlags,
    std::uint8_t globalActiveLithologyMask) noexcept;

void commitCrustalAdvectionSubstep(planetColumns::PlanetColumns& columns,
                                   const CrustalAdvectionSubstepFlags& substepFlags,
                                   std::uint8_t globalActiveLithologyMask, double substepDuration,
                                   std::size_t cellChunkSize, CrustalAdvectionWorkspace& workspace,
                                   ColumnTectonicsStepSummary& summary, core::WorkQueue* workQueue,
                                   ColumnSurfaceResurfacingOutput* surfaceResurfacingOut = nullptr,
                                   double elapsedSeconds = chronology::planetGenerationEnd.epochSeconds);

} // namespace derivean::simulation::columnTectonics::detail
