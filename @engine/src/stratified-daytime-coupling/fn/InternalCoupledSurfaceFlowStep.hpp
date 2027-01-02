#pragma once

#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimePhaseTransfers.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "surface-flow/schema/SurfaceFlowLedger.hpp"

#include <cstdint>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

[[nodiscard]] bool advanceCoupledSurfaceFlowHydrodynamics(CoupledSurfaceFlowTarget& target, double stepDeltaSeconds,
                                                          std::uint32_t substepCount, core::WorkQueue* workQueue,
                                                          CoupledDaytimeBoundaryFluxes& stageFluxesInOut,
                                                          CoupledDaytimePhaseTransfers& stagePhaseTransfersInOut,
                                                          simulation::surfaceFlow::SurfaceFlowLedger& ledgerOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
