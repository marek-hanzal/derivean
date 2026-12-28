#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Exact Neumaier-compensated SI mass inventory of solid matrix, carrier pore fluid,
// and every dissolved reactive solute species inside a StratifiedMatterVolume.
struct StratifiedVolumeMassInventory {
    double totalSolidMassKilograms = 0.0;
    double totalCarrierFluidMassKilograms = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> totalDissolvedSoluteMassKilograms{};
    double totalSystemMassKilograms = 0.0;
    std::uint64_t totalSpanCount = 0U;
    std::uint64_t totalAirGapCount = 0U;
};

} // namespace derivean::engine::stratifiedContinuum
