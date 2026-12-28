#pragma once

#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"
#include "work-queue/service/WorkQueue.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] bool advanceCoupledSurfaceFlowHydrodynamics(
    CoupledSurfaceFlowTarget& target, double stepDeltaSeconds, std::uint32_t substepCount, core::WorkQueue* workQueue,
    CoupledDaytimeBoundaryFluxes& stageFluxesInOut,
    stratifiedContinuum::StratifiedInternalPhaseTransfers& stagePhaseTransfersInOut,
    simulation::surfaceFlow::SurfaceFlowLedger& ledgerOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
