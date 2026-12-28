#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>

namespace derivean::engine::stratifiedContinuum {

// Authoritative internal mass transfers between solid matrix, carrier pore fluid, and dissolved solute species
// during a step or substage, enabling exact per-constituent conservation checks.
struct StratifiedInternalPhaseTransfers {
    double solidifiedCarrierFluidMassKilograms = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> solidifiedSoluteMassKilograms{};
    std::array<double, maximumReactiveSoluteSpeciesCount> dissolvedSolidToSoluteMassKilograms{};
    std::array<double, maximumReactiveSoluteSpeciesCount> precipitatedSoluteToSolidMassKilograms{};
};

} // namespace derivean::engine::stratifiedContinuum
