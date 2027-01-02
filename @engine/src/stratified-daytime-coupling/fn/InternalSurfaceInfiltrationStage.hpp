#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/PorousSurfaceCouplingDiagnostics.hpp"
#include "stratified-daytime-coupling/schema/PorousSurfaceCouplingParameters.hpp"

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

void applyAtmosphericRainfallInfiltration(stratifiedContinuum::StratifiedMatterVolume& volume,
                                          const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                          CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                          const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds,
                                          core::WorkQueue* workQueue, CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                          PorousSurfaceCouplingDiagnostics& diagnosticsInOut);

void applySurfaceFlowInfiltrationAndBankImbibition(
    stratifiedContinuum::StratifiedMatterVolume& volume,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, CoupledSurfaceFlowTarget* surfaceFlowTarget,
    const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds, core::WorkQueue* workQueue,
    CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut, PorousSurfaceCouplingDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
