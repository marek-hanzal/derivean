#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Conserved carrier fluid and multi-species dissolved solute state inside one porous solid span.
// Areal mass inventories stay double-precision for exact conservation while derived intensive
// fields (saturation, solute concentrations, Lekner & Dorf 1988 wet-darkening factor) pack into
// one 64-byte cache line with zero padding holes.
struct PoreFluidState {
    double carrierFluidMassKilogramsPerSquareMeter = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> dissolvedSoluteMassKilogramsPerSquareMeter{};
    std::array<float, maximumReactiveSoluteSpeciesCount> soluteConcentrationKilogramsPerCubicMeter{};
    float saturationFraction = 0.0f;
    float wetDarkeningReflectanceFactor = 1.0f;
};

static_assert(sizeof(PoreFluidState) == 64U, "PoreFluidState must pack cleanly into 64 bytes with zero padding.");

} // namespace derivean::engine::stratifiedContinuum
