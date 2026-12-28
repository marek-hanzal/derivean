#pragma once

#include "brittle-discontinuity/schema/ContinuumFoldField.hpp"
#include "brittle-discontinuity/schema/PreparedShearDiscontinuityPlane.hpp"
#include "brittle-discontinuity/schema/TileStructuralShellCache.hpp"
#include "mesoscale-incision/schema/MesoscaleRoutingGraph.hpp"
#include "mesoscale-incision/schema/PorousPermeabilityField.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::mesoscaleIncision::detail {

struct FloodFrontierNode {
    double routedElevationMeters = 0.0;
    std::uint32_t nodeIndex = 0U;
};

struct SubsurfaceFluidStencil {
    std::vector<double> eastHarmonicConductivity{};
    std::vector<double> southHarmonicConductivity{};
    std::vector<double> eastOutflowDerivative{};
    std::vector<double> westOutflowDerivative{};
    std::vector<double> southOutflowDerivative{};
    std::vector<double> northOutflowDerivative{};
    std::vector<std::uint32_t> activeNodesDescendingBase{};
};

struct SubsurfaceNonlinearCoarseLevel {
    std::uint32_t gridSide = 0U;
    PorousPermeabilityField permeabilityField{};
    std::vector<double> surfaceElevationMeters{};
    std::vector<double> rechargeInputCubicMetersPerSecond{};
    std::vector<double> hydraulicHeadMeters{};
};

struct SubsurfaceLinearMultigridLevel {
    std::uint32_t gridSide = 0U;
    std::vector<double> eastOutflowDerivative{};
    std::vector<double> westOutflowDerivative{};
    std::vector<double> southOutflowDerivative{};
    std::vector<double> northOutflowDerivative{};
    std::vector<double> dirichletConductance{};
    std::vector<double> diagonalDerivative{};
    std::vector<double> inverseDiagonalDerivative{};
    std::vector<double> residualCubicMetersPerSecond{};
    std::vector<double> errorCorrectionMeters{};
    std::vector<std::uint8_t> activeFreeMask{};
};

// Thread-local reusable scratch buffers eliminating per-step and per-tile heap churn across mesoscale solvers.
struct MesoscaleTileSolverWorkspace {
    // Subsurface fluid table exact nonlinear stencil and multigrid hierarchy buffers.
    SubsurfaceFluidStencil subsurfaceStencil{};
    std::vector<SubsurfaceNonlinearCoarseLevel> nonlinearCoarseLevels{};
    std::vector<SubsurfaceLinearMultigridLevel> linearMultigridLevels{};
    std::vector<std::uint8_t> fineActiveFreeMask{};
    std::vector<double> rowResiduals{};
    std::vector<double> seepageDischarges{};

    // Drainage priority-flood and topological stack buffers.
    std::vector<FloodFrontierNode> priorityFloodOpenHeap{};
    std::vector<FloodFrontierNode> priorityFloodPitEntries{};
    std::vector<std::uint32_t> donorWriteCursor{};
    std::vector<std::uint32_t> topologicalWorkStack{};

    // Stratified incision and hillslope transport buffers.
    std::vector<double> preStepElevationMeters{};
    std::vector<double> incisedDepthMeters{};
    std::vector<double> sedimentFluxCubicMeters{};
    std::vector<double> nodeDiffusivity{};
    std::vector<double> nodeCriticalSlope{};
    std::vector<double> upliftVolumeIncrements{};
    std::vector<double> hillslopeElevationDeltaMeters{};
    std::vector<double> hillslopeTalusGainMeters{};

    // Tile-level structural hoisting buffers.
    MesoscaleRoutingGraph routingGraph{};
    std::vector<brittleDiscontinuity::PreparedShearDiscontinuityPlane> preparedPlanes{};
    std::vector<brittleDiscontinuity::ContinuumFoldField> cachedFoldFields{};
    brittleDiscontinuity::TileStructuralShellCache foldShellCache{};
    brittleDiscontinuity::TileStructuralShellCache intrusionShellCache{};
    brittleDiscontinuity::TileStructuralShellCache macroShearShellCache{};
    brittleDiscontinuity::TileStructuralShellCache mesoShearShellCache{};
};

[[nodiscard]] inline MesoscaleTileSolverWorkspace& acquireMesoscaleTileSolverWorkspace() {
    thread_local MesoscaleTileSolverWorkspace workspace{};
    return workspace;
}

} // namespace derivean::engine::mesoscaleIncision::detail
