#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowConfiguration.hpp"
#include "surface-flow/schema/SurfaceFlowGraph.hpp"
#include "surface-flow/schema/SurfaceFlowState.hpp"

#include <array>
#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Non-owning spatial binding between a StratifiedMatterVolume and an overlapping shallow-water
// surface-flow grid (standalone SurfaceFlowState or live LocalSurfaceFlowPatch).
struct CoupledSurfaceFlowTarget {
    const simulation::surfaceFlow::SurfaceFlowGraph* graph = nullptr;
    simulation::surfaceFlow::SurfaceFlowState* state = nullptr;
    surfaceFlowPatch::LocalSurfaceFlowPatch* localPatch = nullptr;
    std::vector<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>>*
        cellDissolvedSoluteMassKilogramsPerSquareMeter = nullptr;

    std::uint32_t cellCountEast = 0U;
    std::uint32_t cellCountRow = 0U;
    double cellSpacingMeters = 1.0;
    double originEastMeters = 0.0;
    double originNorthMeters = 0.0;
    // True when row index increases toward +North (matching StratifiedMatterVolume);
    // false when row index increases toward +South (matching LocalSurfaceFlowPatch).
    bool rowIncreasesNorth = true;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    simulation::surfaceFlow::SurfaceFlowConfiguration solverConfiguration{};
    // Optional precomputed per-column sphere-projected mapping from StratifiedMatterVolume columnIndex
    // to overlapping surface-flow cellIndex (invalidCoupledSurfaceFlowCellIndex when unmapped).
    // When non-empty, supersedes the axis-aligned local (originEastMeters, originNorthMeters) affine projection.
    const std::vector<std::uint32_t>* explicitColumnToSurfaceFlowCellIndex = nullptr;
    // Optional per-cell withdrawn/deposited fluid mass accumulators (kg) for exact partition-of-unity diagnostics.
    std::vector<double>* perCellWithdrawnFluidMassKilograms = nullptr;
    std::vector<double>* perCellDepositedFluidMassKilograms = nullptr;

    [[nodiscard]] bool isValid() const noexcept {
        if (graph == nullptr || state == nullptr || cellCountEast == 0U || cellCountRow == 0U ||
            !(cellSpacingMeters > 0.0)) {
            return false;
        }
        const std::size_t expectedCells = static_cast<std::size_t>(cellCountEast) * cellCountRow;
        if (graph->cellAreasSquareMeters.size() != expectedCells || state->cells.size() != expectedCells ||
            state->edgeUnitDischargesSquareMetersPerSecond.size() != graph->edges.size()) {
            return false;
        }
        if (cellDissolvedSoluteMassKilogramsPerSquareMeter != nullptr &&
            cellDissolvedSoluteMassKilogramsPerSquareMeter->size() != expectedCells) {
            return false;
        }
        return true;
    }
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
