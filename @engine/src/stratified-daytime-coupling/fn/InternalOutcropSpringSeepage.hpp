#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/fn/InternalPorousSurfaceExchangeHelpers.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/PorousSurfaceCouplingParameters.hpp"

#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

void evaluateColumnOutcropSpringDischarges(std::size_t columnIndex, stratifiedContinuum::StratifiedMatterVolume& volume,
                                           const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                           const CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                           const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds,
                                           std::vector<SpringDischargePacket>& packetsOut,
                                           stratifiedContinuum::StratifiedInternalPhaseTransfers& phaseTransfersOut,
                                           double& precipitatedKilogramsOut, double& solidifiedKilogramsOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
