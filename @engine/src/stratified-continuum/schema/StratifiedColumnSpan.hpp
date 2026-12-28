#pragma once

#include "stratified-continuum/schema/PoreFluidState.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// One vertical solid-plus-pore-fluid continuum interval [bottomElevationMeters, topElevationMeters]
// in a Multi-Span RLE column. Gaps between span[k].topElevationMeters and span[k + 1].bottomElevationMeters
// represent explicit open air chambers, alcoves, or under-arch voids.
// Conserved geometric bounds and mass inventories stay double-precision while derived intensive and
// optical fields pack alongside paired uint32_t material/fluid row indices into two 64-byte cache lines.
struct StratifiedColumnSpan {
    double bottomElevationMeters = 0.0;
    double topElevationMeters = 0.0;
    double solidMassKilogramsPerSquareMeter = 0.0;
    PoreFluidState poreFluid{};
    std::uint32_t materialPropertyRowIndex = 0U;
    std::uint32_t carrierFluidPropertyRowIndex = 0U;
    float effectiveSolidGrainDensityKilogramsPerCubicMeter = 2'650.0f;
    float porosityFraction = 0.15f;
    float cementationFraction = 0.50f;
    float brittleDamageFraction = 0.0f;
    float compressiveStressMegapascals = 0.0f;
    float tensileStressMegapascals = 0.0f;
    float effectiveTensileStrengthMegapascals = 2.0f;
    float temperatureKelvin = 288.15f;
};

static_assert(sizeof(StratifiedColumnSpan) == 128U,
              "StratifiedColumnSpan must pack cleanly into 128 bytes with zero padding.");

} // namespace derivean::engine::stratifiedContinuum
