#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/PoreFluidState.hpp"

#include <array>
#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// One vertical solid-plus-pore-fluid continuum interval [bottomElevationMeters, topElevationMeters]
// in a Multi-Span RLE column. Gaps between span[k].topElevationMeters and span[k + 1].bottomElevationMeters
// represent explicit open air chambers, alcoves, or under-arch voids.
// Conserved geometric bounds, solid mass, normalized 7-constituent solid mass fractions, and pore-fluid
// mass inventories stay double-precision while derived intensive and fracture-modulation fields pack cleanly
// into exactly three 64-byte cache lines (192 bytes) with zero padding holes.
struct StratifiedColumnSpan {
    double bottomElevationMeters = 0.0;
    double topElevationMeters = 0.0;
    double solidMassKilogramsPerSquareMeter = 0.0;
    // Normalized conserved solid mineral mass fractions summing to 1.0 across the 7 physical end-members:
    // 0=maficSilicate, 1=felsicSilicate, 2=coarseSiliciclastic, 3=fineArgillaceous,
    // 4=carbonateCrystalline, 5=evaporiteCrystalline, 6=ironOxide.
    std::array<double, solidConstituentEndMemberCount> constituentSolidMassFractions{0.0, 0.0, 1.0, 0.0, 0.0, 0.0, 0.0};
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
    float fracturePermeabilityScale = 1.0f;
    float reactiveSurfaceAreaScale = 1.0f;
};

static_assert(sizeof(StratifiedColumnSpan) == 192U,
              "StratifiedColumnSpan must pack cleanly into 192 bytes (3 cache lines) with zero padding.");

} // namespace derivean::engine::stratifiedContinuum
