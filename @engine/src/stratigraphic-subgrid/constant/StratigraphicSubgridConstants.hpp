#pragma once

#include <cstddef>
#include <cstdint>

namespace derivean::engine::stratigraphicSubgrid {

// Default horizontal cell spacing [m] for the conservative Lagrangian stratigraphic inventory subgrid.
inline constexpr double defaultSubgridCellSpacingMeters = 2'000.0;
inline constexpr double minimumSubgridCellSpacingMeters = 250.0;
inline constexpr double minimumSubgridWindowSpanMeters = 4'000.0;
inline constexpr std::uint32_t minimumSubgridSideCells = 2U;
inline constexpr std::uint32_t maximumSubgridSideCells = 128U;

// Matches simulation::columnStratigraphy::maximumStratigraphicUnitsPerColumn and mesoscaleIncision.
inline constexpr std::uint32_t maximumSubgridHorizonsPerCell = 16U;
inline constexpr std::size_t conservedSolidConstituentCount = 7U;

// Strictly positive spatial weight bounds guaranteeing non-negative subcell masses and exact normalization.
inline constexpr double minimumDisaggregationSpatialWeight = 0.05;
inline constexpr double maximumDisaggregationSpatialWeight = 4.0;

// Physical sub-cell spatial disaggregation modulation amplitudes driven strictly by horizon provenance moments.
inline constexpr double clasticProximalSortingAmplitude = 0.55;
inline constexpr double localizedEmplacementFocusGain = 1.85;
inline constexpr double bathymetricModulationScaleMeters = 1'200.0;
inline constexpr double bathymetricModulationAmplitude = 0.45;
inline constexpr double lagrangianFaciesWavelengthMeters = 32'000.0;

// Deterministic bit-mix salt anchoring subgrid provenance variations to Lagrangian crustMaterialOrigin.
inline constexpr std::uint64_t defaultSubgridSeed = 0x5354524154535542ULL;
inline constexpr std::uint64_t subgridLagrangianSeedSalt = 0x7A4E9C31B52D6F03ULL;

// Reference carrier fluid density [kg/m^3] for pore-space saturation evaluation.
inline constexpr double subgridReferencePoreFluidDensityKilogramsPerCubicMeter = 1'000.0;

} // namespace derivean::engine::stratigraphicSubgrid
