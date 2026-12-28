#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeMassInventory.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimePhaseTransfers.hpp"
#include "stratified-daytime-coupling/schema/CoupledSurfaceFlowTarget.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Computes exact Neumaier-compensated SI mass inventories across both StratifiedMatterVolume
// (partitioned by carrierFluidPropertyRowIndex 0..3) and an optional coupled SurfaceFlowState.
[[nodiscard]] CoupledDaytimeMassInventory computeCoupledDaytimeMassInventory(
    const stratifiedContinuum::StratifiedMatterVolume& volume,
    const CoupledSurfaceFlowTarget* surfaceFlowTarget = nullptr) noexcept;

// Accumulates coupled external boundary fluxes from a substage into a cumulative ledger.
void accumulateCoupledDaytimeBoundaryFluxes(CoupledDaytimeBoundaryFluxes& cumulative,
                                            const CoupledDaytimeBoundaryFluxes& stepFluxes) noexcept;

// Accumulates internal phase transfers (including per-carrier-fluid-row solidification) into a cumulative ledger.
void accumulateCoupledDaytimePhaseTransfers(CoupledDaytimePhaseTransfers& cumulative,
                                            const CoupledDaytimePhaseTransfers& stepTransfers) noexcept;

// Translates stratified-continuum boundary fluxes and phase transfers into per-carrier-fluid-row coupled daytime
// ledgers, returning false if any carrier fluid row exhibits unexplained positive gain (fluid-row transmutation).
[[nodiscard]] bool appendStratifiedContinuumStepBalances(
    const CoupledDaytimeMassInventory& inventoryBefore, const CoupledDaytimeMassInventory& inventoryAfter,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, std::uint32_t rechargeCarrierFluidRowIndex,
    const stratifiedContinuum::StratifiedVolumeBoundaryFluxes& continuumFluxes,
    const stratifiedContinuum::StratifiedInternalPhaseTransfers& continuumPhaseTransfers, double relativeTolerance,
    CoupledDaytimeBoundaryFluxes& coupledFluxesInOut,
    CoupledDaytimePhaseTransfers& coupledPhaseTransfersInOut) noexcept;

// Verifies strict constituent mass conservation independently across solid matrix, combined fluid,
// every carrierFluidPropertyRowIndex (0..3), every dissolved solute species, and total coupled mass.
[[nodiscard]] bool verifyCoupledDaytimeMassConservation(const CoupledDaytimeMassInventory& inventoryBefore,
                                                        const CoupledDaytimeMassInventory& inventoryAfter,
                                                        const CoupledDaytimeBoundaryFluxes& stepBoundaryFluxes,
                                                        const CoupledDaytimePhaseTransfers& internalPhaseTransfers,
                                                        double relativeTolerance, double& maximumRelativeErrorOut,
                                                        double& absoluteTotalResidualKilogramsOut) noexcept;

} // namespace derivean::engine::stratifiedDaytimeCoupling
