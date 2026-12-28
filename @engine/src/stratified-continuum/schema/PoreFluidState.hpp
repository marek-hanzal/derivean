#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Conserved carrier fluid and multi-species dissolved solute state inside one porous solid span.
// Saturation, solute concentrations, and Lekner & Dorf (1988) wet-darkening factor stay synchronized
// with the authoritative areal mass inventories.
struct PoreFluidState {
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    double carrierFluidMassKilogramsPerSquareMeter = 0.0;
    double saturationFraction = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> dissolvedSoluteMassKilogramsPerSquareMeter{};
    std::array<double, maximumReactiveSoluteSpeciesCount> soluteConcentrationKilogramsPerCubicMeter{};
    double wetDarkeningReflectanceFactor = 1.0;
};

} // namespace derivean::engine::stratifiedContinuum
