#pragma once

#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"
#include "stratified-continuum/schema/StratifiedVolumeMassInventory.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Complete physical diagnostics and per-constituent conservation verification record for one evolution step.
struct StratifiedEvolutionStepReport {
    bool stepAccepted = false;
    double maximumRelativeMassError = 0.0;
    double maximumSubstepRelativeMassError = 0.0;
    double absoluteTotalMassResidualKilograms = 0.0;
    StratifiedVolumeMassInventory inventoryBefore{};
    StratifiedVolumeMassInventory inventoryAfter{};
    StratifiedVolumeBoundaryFluxes stepBoundaryFluxes{};
    StratifiedInternalPhaseTransfers stepInternalPhaseTransfers{};
    std::uint64_t collapsedSpanCount = 0U;
    std::uint64_t openedVoidSpanCount = 0U;
    double solidifiedCarrierFluidMassKilograms = 0.0;
    double netDissolvedSolidMassKilograms = 0.0;
    double netPrecipitatedSolidMassKilograms = 0.0;
};

} // namespace derivean::engine::stratifiedContinuum
