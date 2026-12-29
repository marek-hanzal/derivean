#pragma once

#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"
#include "stratified-continuum/schema/StratifiedVolumeMassInventory.hpp"

namespace derivean::engine::stratifiedContinuum {

// Computes exact Neumaier-compensated SI mass inventories across all solid, carrier fluid, and solute pools,
// optionally accumulating per-carrier-fluid-row mass totals in the same single span pass.
[[nodiscard]] StratifiedVolumeMassInventory computeStratifiedVolumeMassInventory(
    const StratifiedMatterVolume& volume,
    std::array<double, maximumCarrierFluidRows>* carrierFluidMassByRowOut = nullptr,
    bool* hasInvalidCarrierFluidRowOut = nullptr) noexcept;

// Accumulates step boundary fluxes into cumulative boundary fluxes.
void accumulateBoundaryFluxes(StratifiedVolumeBoundaryFluxes& cumulative,
                              const StratifiedVolumeBoundaryFluxes& stepFluxes) noexcept;

// Accumulates step internal phase transfers into cumulative internal phase transfers.
void accumulateInternalPhaseTransfers(StratifiedInternalPhaseTransfers& cumulative,
                                      const StratifiedInternalPhaseTransfers& stepTransfers) noexcept;

// Verifies strict conservation and non-negativity independently for solid matrix, carrier fluid,
// every dissolved solute species, and total system mass within relativeTolerance.
[[nodiscard]] bool verifyStratifiedStepMassConservation(const StratifiedVolumeMassInventory& inventoryBefore,
                                                        const StratifiedVolumeMassInventory& inventoryAfter,
                                                        const StratifiedVolumeBoundaryFluxes& stepBoundaryFluxes,
                                                        const StratifiedInternalPhaseTransfers& internalPhaseTransfers,
                                                        double relativeTolerance, double& maximumRelativeErrorOut,
                                                        double& absoluteTotalResidualKilogramsOut) noexcept;

// Convenience overload when no internal phase conversion occurs during the checked interval.
[[nodiscard]] bool verifyStratifiedStepMassConservation(const StratifiedVolumeMassInventory& inventoryBefore,
                                                        const StratifiedVolumeMassInventory& inventoryAfter,
                                                        const StratifiedVolumeBoundaryFluxes& stepBoundaryFluxes,
                                                        double relativeTolerance, double& maximumRelativeErrorOut,
                                                        double& absoluteTotalResidualKilogramsOut) noexcept;

} // namespace derivean::engine::stratifiedContinuum
