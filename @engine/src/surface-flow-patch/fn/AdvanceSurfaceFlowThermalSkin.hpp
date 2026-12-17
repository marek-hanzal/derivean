#pragma once

#include "surface-flow-patch/fn/EvaluateConvectiveCrustFoundering.hpp"
#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow-patch/schema/PreStepThermalSkinSnapshot.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <span>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::engine::surfaceFlowPatch {

struct CellRadiativeSkinOutcome {
    double radiatedEnergyJoules = 0.0;
    double absorbedSolarEnergyJoules = 0.0;
    double substrateConductionEnergyJoules = 0.0;
    double netSolidifiedVolumeCubicMeters = 0.0;
};

// Advances one cell's coupled two-layer radiative/conductive/kinematic thermal balance and optional phase exchange.
[[nodiscard]] CellRadiativeSkinOutcome advanceSingleCellRadiativeSurfaceSkin(
    simulation::surfaceFlow::SurfaceFlowCellState& cellInOut, double& skinTemperatureKelvinInOut,
    double cellAreaSquareMeters, double advectedSkinAnomalyJoules, double renewalRatePerSecond, double substepSeconds,
    const simulation::surfaceFlow::SurfaceFlowConfiguration& configuration,
    double conductiveBoundaryLayerMeters = defaultRadiativeConductiveBoundaryLayerMeters) noexcept;

// Captures pre-substep surface elevation, mobile volume, density, and exact skin thermal energy anomaly.
void capturePreStepThermalSkinSnapshot(const LocalSurfaceFlowPatch& patch, PreStepThermalSkinSnapshot& snapshotOut);

// Computes the mean wet skin-to-bulk temperature ratio directly from live substep cell and skin temperature buffers.
[[nodiscard]] double computeMeanWetTileSkinTemperatureRatio(
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> cells,
    std::span<const double> skinTemperaturesKelvin) noexcept;

// Conservatively advects pre-step skin thermal energy anomalies across internal edges and open boundaries,
// recording exact signed per-edge transferred skin energies [J] (firstCell -> secondCell) and applying
// co-evolved quiescent ambient skin cooling to incoming open-ocean boundary inflow when provided.
void advectSkinEnergyAnomaliesConservatively(
    const simulation::surfaceFlow::SurfaceFlowGraph& graph,
    const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace, PreStepThermalSkinSnapshot& snapshot,
    std::span<const simulation::surfaceFlow::SurfaceFlowCellState> cells = {},
    std::span<const double> perTileAmbientSkinRatios = {}, std::size_t cellsPerTile = 0U,
    core::WorkQueue* workQueue = nullptr,
    std::span<const ActiveTileConvectiveThermalSummary> perTileConvectiveSummaries = {},
    std::span<const LocalSurfaceFlowPatch* const> tiles = {}, double runningElapsedSeconds = 0.0);

// Computes total two-layer column thermal energy [J] (bulk interior + upper radiative skin) across all wet cells.
[[nodiscard]] double computePatchTotalTwoLayerThermalEnergyJoules(const LocalSurfaceFlowPatch& patch) noexcept;

// Advances conservative upwind skin anomaly advection, coupled implicit two-layer radiative/conductive/kinematic
// thermal balance (bulk magma + upper radiative skin), and optional conservative phase solidification/remelting.
void advancePatchRadiativeSurfaceSkin(LocalSurfaceFlowPatch& patch, PreStepThermalSkinSnapshot& preStepSnapshot,
                                      const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
                                      double substepSeconds, core::WorkQueue* workQueue,
                                      simulation::surfaceFlow::SurfaceFlowLedger& ledgerInOut);

} // namespace derivean::engine::surfaceFlowPatch
