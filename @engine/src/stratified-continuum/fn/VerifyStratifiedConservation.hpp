#pragma once

#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"
#include "stratified-continuum/schema/StratifiedVolumeMassInventory.hpp"

namespace derivean::engine::stratifiedContinuum {

// Computes exact Neumaier-compensated SI mass inventories across all solid, carrier fluid, and solute pools.
[[nodiscard]] StratifiedVolumeMassInventory computeStratifiedVolumeMassInventory(
    const StratifiedMatterVolume& volume) noexcept;

// Accumulates step boundary fluxes into cumulative boundary fluxes.
void accumulateBoundaryFluxes(StratifiedVolumeBoundaryFluxes& cumulative,
                              const StratifiedVolumeBoundaryFluxes& stepFluxes) noexcept;

// Verifies strict conservation of total system mass across a step or substep within relativeTolerance.
[[nodiscard]] bool verifyStratifiedStepMassConservation(const StratifiedVolumeMassInventory& inventoryBefore,
                                                        const StratifiedVolumeMassInventory& inventoryAfter,
                                                        const StratifiedVolumeBoundaryFluxes& stepBoundaryFluxes,
                                                        double relativeTolerance, double& relativeErrorOut,
                                                        double& absoluteResidualKilogramsOut) noexcept;

} // namespace derivean::engine::stratifiedContinuum
