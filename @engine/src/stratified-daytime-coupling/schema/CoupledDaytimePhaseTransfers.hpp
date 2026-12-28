#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"

#include <array>

namespace derivean::engine::stratifiedDaytimeCoupling {

// Authoritative internal mass transfers across solid matrix, per-row carrier fluids,
// and dissolved reactive solute species during one coupled DayTime substage or full step.
struct CoupledDaytimePhaseTransfers {
    stratifiedContinuum::StratifiedInternalPhaseTransfers baseTransfers{};
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> solidifiedCarrierFluidMassByRowKilograms{};
};

} // namespace derivean::engine::stratifiedDaytimeCoupling
