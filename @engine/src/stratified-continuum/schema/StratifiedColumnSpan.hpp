#pragma once

#include "stratified-continuum/schema/PoreFluidState.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// One vertical solid-plus-pore-fluid continuum interval [bottomElevationMeters, topElevationMeters]
// in a Multi-Span RLE column. Gaps between span[k].topElevationMeters and span[k + 1].bottomElevationMeters
// represent explicit open air chambers, alcoves, or under-arch voids.
struct StratifiedColumnSpan {
    double bottomElevationMeters = 0.0;
    double topElevationMeters = 0.0;
    std::uint32_t materialPropertyRowIndex = 0U;
    double solidMassKilogramsPerSquareMeter = 0.0;
    double effectiveSolidGrainDensityKilogramsPerCubicMeter = 2'650.0;
    double porosityFraction = 0.15;
    double cementationFraction = 0.50;
    double brittleDamageFraction = 0.0;
    double compressiveStressMegapascals = 0.0;
    double tensileStressMegapascals = 0.0;
    double effectiveTensileStrengthMegapascals = 2.0;
    double temperatureKelvin = 288.15;
    PoreFluidState poreFluid{};
};

} // namespace derivean::engine::stratifiedContinuum
