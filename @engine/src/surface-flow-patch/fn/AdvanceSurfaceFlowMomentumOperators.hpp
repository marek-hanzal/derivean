#pragma once

#include "surface-flow-patch/schema/LocalAstronomicalTidalForcing.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "time/schema/SimulationClock.hpp"

#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <vector>

namespace derivean::engine::surfaceFlowPatch {

// Deterministic compressed-grid internal edge index matching buildRegularGridSurfaceFlowGraph and
// buildWorldSurfaceFlowTileGraph.
[[nodiscard]] constexpr std::size_t horizontalInternalEdgeIndex(std::uint32_t row, std::uint32_t column,
                                                                std::uint32_t gridSideCells) noexcept {
    const std::size_t edgesPerFullRow = 2U * static_cast<std::size_t>(gridSideCells) - 1U;
    if (row + 1U < gridSideCells) {
        return static_cast<std::size_t>(row) * edgesPerFullRow + 2U * static_cast<std::size_t>(column);
    }
    return static_cast<std::size_t>(gridSideCells - 1U) * edgesPerFullRow + static_cast<std::size_t>(column);
}

[[nodiscard]] constexpr std::size_t verticalInternalEdgeIndex(std::uint32_t row, std::uint32_t column,
                                                              std::uint32_t gridSideCells) noexcept {
    const std::size_t edgesPerFullRow = 2U * static_cast<std::size_t>(gridSideCells) - 1U;
    const std::size_t horizontalContribution = (column + 1U < gridSideCells) ? 1U : 0U;
    return static_cast<std::size_t>(row) * edgesPerFullRow + 2U * static_cast<std::size_t>(column) +
           horizontalContribution;
}

// Computes well-balanced sill-aware wet face depth [m] across an internal edge joining two cells.
[[nodiscard]] double computeSurfaceFlowEdgeWetDepth(const LocalSurfaceFlowPatch& patch, std::size_t firstIndex,
                                                    std::size_t secondIndex) noexcept;

// Evaluates the effective temperature- and melt-dependent shear viscosity [Pa*s] of a surface-flow cell.
[[nodiscard]] double evaluateCellShearViscosityPascalSeconds(
    const simulation::surfaceFlow::SurfaceFlowCellState& cell) noexcept;

// Evaluates the coordinate-free rotating-frame forced Laplace barotropic tidal velocity [m/s]
// (Laplace 1775; Lamb 1932 §215; Gill 1982 §8.4) under Moon + Sun degree-2 tidal forcing and nonlinear
// laminar + turbulent bed friction. Identically zero when tidal forcing is absent or depth is dry.
[[nodiscard]] glm::dvec3 evaluateForcedLaplaceTidalVelocityMetersPerSecond(
    const LocalAstronomicalTidalForcing& forcing, double planetRadiusMeters, glm::dvec3 directionUnit,
    double mobileDepthMeters, double effectiveViscosityPascalSeconds, double densityKilogramsPerCubicMeter,
    double turbulentDragCoefficient) noexcept;

// Initializes edge unit discharges from the authoritative global planetary velocity plus the exact
// rotating-frame forced Laplace tidal current at initialClock (zero when forcing and global velocity vanish).
void initializePatchPlanetaryEdgeDischarges(LocalSurfaceFlowPatch& patch,
                                            const simulation::time::SimulationClock& initialClock);

// Advances staggered edge unit discharges through exact Arakawa C-grid orthogonal Coriolis rotation
// (Sadourny 1975; Gill 1982 §4.3) and conservative Courant-bounded upwind momentum advection (Casulli 1990).
// Strictly zero on quiescent zero-discharge states.
void advancePatchMomentumPreStep(LocalSurfaceFlowPatch& patch, const LocalAstronomicalTidalForcing& forcing,
                                 double substepSeconds, std::vector<double>& scratchDischarges);

// Evaluates the open-face length-weighted interior outward normal unit discharge [m^2/s] at a rim cell for
// Flather (1976) / Blayo & Debreu (2005) Riemann-characteristic open-boundary radiation.
[[nodiscard]] double computeCellOpenBoundaryOutwardDischarge(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                                             std::uint32_t column) noexcept;

// Evaluates the open-face length-weighted external planetary (Laplace tidal + global) outward normal unit discharge
// [m^2/s] at a rim cell for incoming characteristic forcing (identically zero when astronomy and global velocity are
// absent).
[[nodiscard]] double computeCellOpenBoundaryExternalDischarge(const LocalSurfaceFlowPatch& patch,
                                                              const LocalAstronomicalTidalForcing& forcing,
                                                              std::uint32_t row, std::uint32_t column) noexcept;

// Computes total physical open boundary face length [m] on a rim cell of a tile graph.
[[nodiscard]] double computeTileRimOpenFaceLengthMeters(const simulation::surfaceFlow::SurfaceFlowGraph& graph,
                                                        std::uint32_t row, std::uint32_t column,
                                                        std::uint32_t side) noexcept;

// Updates a rim cell's Flather / Riemann-characteristic open-boundary relaxation rate and prescribed head.
void applyCellOpenBoundaryCharacteristic(const LocalSurfaceFlowPatch& patch,
                                         const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                         std::uint32_t column, double openFaceLengthMeters, double cellAreaSquareMeters,
                                         simulation::surfaceFlow::SurfaceFlowCellState& cellInOut) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
