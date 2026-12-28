#pragma once

#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeMassInventory.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"

namespace derivean::engine::stratifiedDaytimeCoupling {

// Computes exact Neumaier-compensated SI mass inventories across both StratifiedMatterVolume
// and an optional coupled SurfaceFlowState.
[[nodiscard]] CoupledDaytimeMassInventory computeCoupledDaytimeMassInventory(
    const stratifiedContinuum::StratifiedMatterVolume& volume,
    const CoupledSurfaceFlowTarget* surfaceFlowTarget = nullptr) noexcept;

// Accumulates coupled external boundary fluxes from a substage into a cumulative ledger.
void accumulateCoupledDaytimeBoundaryFluxes(CoupledDaytimeBoundaryFluxes& cumulative,
                                            const CoupledDaytimeBoundaryFluxes& stepFluxes) noexcept;

// Translates stratified-continuum boundary fluxes into the coupled daytime external boundary ledger.
void appendStratifiedContinuumBoundaryFluxes(
    CoupledDaytimeBoundaryFluxes& coupledFluxesInOut,
    const stratifiedContinuum::StratifiedVolumeBoundaryFluxes& continuumFluxes) noexcept;

// Verifies strict constituent mass conservation independently across solid matrix, combined fluid
// (pore carrier fluid + mobile surface flow), every dissolved solute species, and total coupled mass.
[[nodiscard]] bool verifyCoupledDaytimeMassConservation(
    const CoupledDaytimeMassInventory& inventoryBefore, const CoupledDaytimeMassInventory& inventoryAfter,
    const CoupledDaytimeBoundaryFluxes& stepBoundaryFluxes,
    const stratifiedContinuum::StratifiedInternalPhaseTransfers& internalPhaseTransfers, double relativeTolerance,
    double& maximumRelativeErrorOut, double& absoluteTotalResidualKilogramsOut) noexcept;

} // namespace derivean::engine::stratifiedDaytimeCoupling
