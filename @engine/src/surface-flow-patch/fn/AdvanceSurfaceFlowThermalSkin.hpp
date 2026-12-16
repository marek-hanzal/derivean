#pragma once

#include "surface-flow-patch/schema/LocalSurfaceFlowPatch.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "surface-flow/schema/SurfaceFlowWorkspace.hpp"

#include <vector>

namespace derivean::core {
class WorkQueue;
}

namespace derivean::engine::surfaceFlowPatch {

// Reusable per-substep pre-advection thermal skin snapshot avoiding per-frame allocations.
struct PreStepThermalSkinSnapshot {
    std::vector<double> surfaceElevationsMeters;
    std::vector<double> mobileVolumesCubicMeters;
    std::vector<double> skinEnergyAnomaliesJoules;
    std::vector<double> cellOutflowVolumesCubicMeters;
    std::vector<double> advectedSkinAnomaliesJoules;
};

// Captures pre-substep surface elevation, mobile volume, and exact skin thermal energy anomaly before hydrodynamics.
void capturePreStepThermalSkinSnapshot(const LocalSurfaceFlowPatch& patch, PreStepThermalSkinSnapshot& snapshotOut);

// Conservatively advects pre-step skin thermal energy anomalies across internal edges and open boundaries.
void advectSkinEnergyAnomaliesConservatively(const simulation::surfaceFlow::SurfaceFlowGraph& graph,
                                             const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
                                             PreStepThermalSkinSnapshot& snapshot);

// Computes total two-layer column thermal energy [J] (bulk interior + upper radiative skin) across all wet cells.
[[nodiscard]] double computePatchTotalTwoLayerThermalEnergyJoules(const LocalSurfaceFlowPatch& patch) noexcept;

// Advances conservative upwind skin anomaly advection, coupled implicit two-layer radiative/conductive/kinematic
// thermal balance (bulk magma + upper radiative skin), and optional conservative phase solidification/remelting.
void advancePatchRadiativeSurfaceSkin(LocalSurfaceFlowPatch& patch, PreStepThermalSkinSnapshot& preStepSnapshot,
                                      const simulation::surfaceFlow::SurfaceFlowWorkspace& workspace,
                                      double substepSeconds, core::WorkQueue* workQueue,
                                      simulation::surfaceFlow::SurfaceFlowLedger& ledgerInOut);

} // namespace derivean::engine::surfaceFlowPatch
