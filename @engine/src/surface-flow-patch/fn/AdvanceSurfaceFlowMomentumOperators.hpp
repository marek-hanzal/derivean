#pragma once

#include "surface-flow-patch/schema/LocalAstronomicalTidalForcing.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/WorldSurfaceFlowSeamDescriptor.hpp"
#include "time/schema/SimulationClock.hpp"

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <glm/vec3.hpp>
#include <span>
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

// Computes well-balanced sill-aware wet face depth [m] between two adjacent surface-flow cells.
[[nodiscard]] double computePairCellsWetDepthMeters(
    const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
    const simulation::surfaceFlow::SurfaceFlowCellState& secondCell) noexcept;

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

// Evaluates the initial physical unit discharge [m^2/s] projected along edgeTangentUnit across a pair of adjacent
// cells from global planetary tangent velocity plus rotating-frame forced Laplace tidal flow.
[[nodiscard]] double evaluatePairEdgeInitialDischargeSquareMetersPerSecond(
    const simulation::surfaceFlow::SurfaceFlowCellState& firstCell,
    const simulation::surfaceFlow::SurfaceFlowCellState& secondCell, glm::dvec3 midpointDirectionUnit,
    glm::dvec3 edgeTangentUnit, glm::dvec3 globalTangentVelocityMetersPerSecond,
    const LocalAstronomicalTidalForcing& forcing, double planetRadiusMeters, double turbulentDragCoefficient,
    bool enableAstronomicalForcing) noexcept;

// Initializes edge unit discharges from the authoritative global planetary velocity plus the exact
// rotating-frame forced Laplace tidal current at initialClock (zero when forcing and global velocity vanish).
void initializePatchPlanetaryEdgeDischarges(LocalSurfaceFlowPatch& patch,
                                            const simulation::time::SimulationClock& initialClock);

// Optional coupled-border discharge reader for one tile inside a coupled multi-tile domain.
// Carries both normal seam edges and the adjacent neighbor tile's parallel tangential edge halo.
struct TileBorderDischargeView {
    const double* discharges = nullptr;
    std::uint32_t edgeCount = 0U;
    double axisSign = 1.0;
    bool reverseSlotOrder = false;
    const double* neighborInternalDischarges = nullptr;
    TileBorderSide neighborBorderSide = TileBorderSide::West;
    std::uint32_t neighborGridSideCells = 0U;
    bool reverseTangentialSlotOrder = false;

    [[nodiscard]] bool valid() const noexcept {
        return discharges != nullptr && edgeCount > 0U;
    }

    [[nodiscard]] bool hasTangentialHalo() const noexcept {
        return neighborInternalDischarges != nullptr && neighborGridSideCells >= 2U;
    }

    [[nodiscard]] double readAxisAlignedDischarge(std::uint32_t slot) const noexcept {
        if (!valid() || slot >= edgeCount) {
            return 0.0;
        }
        const std::uint32_t mappedSlot = reverseSlotOrder ? (edgeCount - 1U - slot) : slot;
        return axisSign * discharges[mappedSlot];
    }

    [[nodiscard]] double readTangentialEdgeDischarge(std::uint32_t alongSlot) const noexcept {
        if (!hasTangentialHalo() || alongSlot + 1U >= neighborGridSideCells) {
            return 0.0;
        }
        const std::uint32_t mappedFirst =
            reverseTangentialSlotOrder ? (neighborGridSideCells - 1U - alongSlot) : alongSlot;
        const std::uint32_t mappedSecond =
            reverseTangentialSlotOrder ? (neighborGridSideCells - 2U - alongSlot) : (alongSlot + 1U);
        const std::uint32_t lowerSlot = std::min(mappedFirst, mappedSecond);
        const double directionSign = reverseTangentialSlotOrder ? -1.0 : 1.0;
        if (neighborBorderSide == TileBorderSide::North || neighborBorderSide == TileBorderSide::South) {
            const std::uint32_t neighborRow =
                neighborBorderSide == TileBorderSide::North ? 0U : (neighborGridSideCells - 1U);
            return directionSign * neighborInternalDischarges[horizontalInternalEdgeIndex(neighborRow, lowerSlot,
                                                                                          neighborGridSideCells)];
        }
        const std::uint32_t neighborColumn =
            neighborBorderSide == TileBorderSide::West ? 0U : (neighborGridSideCells - 1U);
        return directionSign *
               neighborInternalDischarges[verticalInternalEdgeIndex(lowerSlot, neighborColumn, neighborGridSideCells)];
    }
};

struct TileFourBorderDischarges {
    TileBorderDischargeView west{};
    TileBorderDischargeView east{};
    TileBorderDischargeView north{};
    TileBorderDischargeView south{};
};

// Populates or reuses the per-tile cached Arakawa C-grid Coriolis cosine/sine tables for the given spin and substep.
void ensureTileCoriolisRotationCache(std::span<const glm::dvec3> cellDirectionsUnit, std::uint32_t gridSideCells,
                                     std::size_t internalEdgeCount, double planetSpinAngularVelocityRadiansPerSecond,
                                     double substepSeconds, TileCoriolisRotationCache& cacheInOut);

// Advances staggered internal edge discharges across rows [beginRow, endRow) of one tile slice through Arakawa
// C-grid Coriolis rotation (using optional cached trig factors) and Courant-bounded upwind momentum advection.
void advanceTileRowStripMomentumOperators(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                          std::span<const glm::dvec3> cellDirectionsUnit,
                                          std::span<const simulation::surfaceFlow::SurfaceFlowEdge> tileInternalEdges,
                                          std::span<const double> readInternalDischarges,
                                          std::span<double> writeInternalDischarges,
                                          const TileFourBorderDischarges& borderDischarges, std::uint32_t gridSideCells,
                                          std::uint32_t beginRow, std::uint32_t endRow, bool applyCoriolis,
                                          double planetSpinAngularVelocityRadiansPerSecond, double substepSeconds,
                                          bool runCoriolisPhase,
                                          const TileCoriolisRotationCache* coriolisCache = nullptr) noexcept;

// Advances staggered internal edge discharges of one tile slice (single patch or tile within a coupled domain)
// through Arakawa C-grid Coriolis rotation and Courant-bounded upwind momentum advection using optional live
// border seam discharges.
void advanceTileSliceMomentumOperators(std::span<const simulation::surfaceFlow::SurfaceFlowCellState> tileCells,
                                       std::span<const glm::dvec3> cellDirectionsUnit,
                                       std::span<const simulation::surfaceFlow::SurfaceFlowEdge> tileInternalEdges,
                                       std::span<const double> readInternalDischarges,
                                       std::span<double> writeInternalDischarges,
                                       const TileFourBorderDischarges& borderDischarges, std::uint32_t gridSideCells,
                                       bool applyCoriolis, double planetSpinAngularVelocityRadiansPerSecond,
                                       double substepSeconds, bool runCoriolisPhase,
                                       const TileCoriolisRotationCache* coriolisCache = nullptr) noexcept;

// Advances staggered edge unit discharges through exact Arakawa C-grid orthogonal Coriolis rotation
// (Sadourny 1975; Gill 1982 §4.3) and conservative Courant-bounded upwind momentum advection (Casulli 1990).
// Strictly zero on quiescent zero-discharge states.
void advancePatchMomentumPreStep(LocalSurfaceFlowPatch& patch, const LocalAstronomicalTidalForcing& forcing,
                                 double substepSeconds, std::vector<double>& scratchDischarges);

// Evaluates the open-face length-weighted interior outward normal unit discharge [m^2/s] at a rim cell for
// Flather (1976) / Blayo & Debreu (2005) Riemann-characteristic open-boundary radiation, restricted to openSidesMask.
[[nodiscard]] double computeCellOpenBoundaryOutwardDischarge(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                                             std::uint32_t column,
                                                             std::uint8_t openSidesMask = 0x0FU) noexcept;

// Evaluates the open-face length-weighted external planetary (Laplace tidal + global) outward normal unit discharge
// [m^2/s] at a rim cell for incoming characteristic forcing, restricted to openSidesMask.
[[nodiscard]] double computeCellOpenBoundaryExternalDischarge(const LocalSurfaceFlowPatch& patch,
                                                              const LocalAstronomicalTidalForcing& forcing,
                                                              std::uint32_t row, std::uint32_t column,
                                                              std::uint8_t openSidesMask = 0x0FU) noexcept;

// Computes open-face length-weighted outward normal projection of a 3D tangent vector at a rim cell.
[[nodiscard]] double computeCellOpenBoundaryOutwardProjection(const LocalSurfaceFlowPatch& patch, std::uint32_t row,
                                                              std::uint32_t column, std::uint8_t openSidesMask,
                                                              glm::dvec3 tangentVector) noexcept;

// Computes total physical open boundary face length [m] on a rim cell of a tile graph for openSidesMask.
[[nodiscard]] double computeTileRimOpenFaceLengthMeters(const simulation::surfaceFlow::SurfaceFlowGraph& graph,
                                                        std::uint32_t row, std::uint32_t column, std::uint32_t side,
                                                        std::uint8_t openSidesMask = 0x0FU) noexcept;

// Updates a rim cell's Flather / Riemann-characteristic open-boundary relaxation rate and prescribed head
// using explicit internalDischarges (either patch.state or a coupled domain buffer) and effective elapsedSeconds.
void applyCellOpenBoundaryCharacteristicWithDischarges(
    const LocalSurfaceFlowPatch& patch, std::span<const double> internalDischarges,
    const LocalAstronomicalTidalForcing& forcing, std::uint32_t row, std::uint32_t column, double openFaceLengthMeters,
    double cellAreaSquareMeters, simulation::surfaceFlow::SurfaceFlowCellState& cellInOut,
    std::uint8_t openSidesMask = 0x0FU, double elapsedSeconds = 0.0) noexcept;

// Updates a rim cell's Flather / Riemann-characteristic open-boundary relaxation rate and prescribed head.
void applyCellOpenBoundaryCharacteristic(const LocalSurfaceFlowPatch& patch,
                                         const LocalAstronomicalTidalForcing& forcing, std::uint32_t row,
                                         std::uint32_t column, double openFaceLengthMeters, double cellAreaSquareMeters,
                                         simulation::surfaceFlow::SurfaceFlowCellState& cellInOut,
                                         std::uint8_t openSidesMask = 0x0FU, double elapsedSeconds = 0.0) noexcept;

} // namespace derivean::engine::surfaceFlowPatch
