#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"
#include "stratified-daytime-coupling/schema/PorousSurfaceCouplingParameters.hpp"
#include "work-queue/service/WorkQueue.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

struct PorousSurfaceCouplingDiagnostics {
    double infiltratedRainfallFluidMassKilograms = 0.0;
    double infiltratedSurfaceFlowFluidMassKilograms = 0.0;
    double lateralBankImbibedFluidMassKilograms = 0.0;
    double springDischargedFluidMassKilograms = 0.0;
    double springMouthPrecipitatedSolidMassKilograms = 0.0;
    double springMouthSolidifiedFluidMassKilograms = 0.0;
};

// Executes exact mass-conserving bidirectional fluid and solute exchange between an optional
// surface-flow grid, atmospheric rainfall, and the porous StratifiedMatterVolume:
//  1. Rainfall infiltration + infiltration-excess overland runoff into surface-flow cells.
//  2. Flooded surface-flow vertical infiltration into top exposed porous spans.
//  3. Lateral capillary bank imbibition from flooded channel cells into adjacent dry bank walls.
//  4. Perched saturated outcrop spring seepage back into adjacent surface-flow cells, including
//     Steefel & Lasaga (1994) spring-mouth precipitation and cooling fracture-melt freezing.
void advancePorousSurfaceFlowCoupling(
    stratifiedContinuum::StratifiedMatterVolume& volume,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, CoupledSurfaceFlowTarget* surfaceFlowTarget,
    const PorousSurfaceCouplingParameters& parameters, double stepDeltaSeconds, core::WorkQueue* workQueue,
    CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
    stratifiedContinuum::StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut,
    PorousSurfaceCouplingDiagnostics& diagnosticsInOut);

} // namespace derivean::engine::stratifiedDaytimeCoupling
