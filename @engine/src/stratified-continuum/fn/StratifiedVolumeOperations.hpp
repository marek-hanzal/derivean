#pragma once

#include "stratified-continuum/schema/FlatColumnBucketArena.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

#include <array>
#include <cstdint>
#include <span>
#include <vector>

namespace derivean::core {
class WorkQueue;
} // namespace derivean::core

namespace derivean::engine::stratifiedContinuum {

using StratifiedColumnSpanBucket = InlineColumnBucket<StratifiedColumnSpan, 4U>;
using StratifiedColumnSpanArena = FlatChunkedColumnArena<StratifiedColumnSpan>;

extern template struct FlatChunkedColumnArena<StratifiedColumnSpan>;

// Builds a physically consistent single-end-member StratifiedColumnSpan from initial geometric, porosity, and fluid
// parameters.
[[nodiscard]] StratifiedColumnSpan makeStratifiedColumnSpan(
    double bottomElevationMeters, double topElevationMeters, std::uint32_t materialPropertyRowIndex,
    double initialPorosityFraction, double initialCementationFraction, double initialBrittleDamageFraction,
    double temperatureKelvin, std::uint32_t carrierFluidPropertyRowIndex, double initialSaturationFraction,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& initialSoluteConcentrationsKilogramsPerCubicMeter,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept;

// Builds a physically consistent multi-constituent StratifiedColumnSpan directly from conserved 7-constituent solid
// areal masses [kg/m^2], pore-fluid areal mass [kg/m^2], and dissolved solute areal masses [kg/m^2].
[[nodiscard]] StratifiedColumnSpan makeStratifiedColumnSpanFromMixture(
    double bottomElevationMeters, double topElevationMeters,
    const std::array<double, solidConstituentEndMemberCount>& constituentSolidMassKilogramsPerSquareMeter,
    double initialCementationFraction, double initialBrittleDamageFraction, double temperatureKelvin,
    std::uint32_t carrierFluidPropertyRowIndex, double carrierFluidMassKilogramsPerSquareMeter,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& dissolvedSoluteMassKilogramsPerSquareMeter,
    double fracturePermeabilityScale, double reactiveSurfaceAreaScale,
    const StratifiedContinuumMaterialCatalog& catalog) noexcept;

// Synchronizes derived span state (porosity, saturation, solute concentrations, wet darkening, tensile strength)
// strictly from authoritative conserved areal mass inventories and continuous 7-constituent mixture properties.
void synchronizeSpanDerivedState(StratifiedColumnSpan& span,
                                 const StratifiedContinuumMaterialCatalog& catalog) noexcept;

// Sorts column spans, removes depleted spans, and merges micro-slivers in-place while preserving 100% of solid,
// carrier fluid, and dissolved solute mass (routing overflow into adjacent spans or drained-void outputs).
void canonicalizeColumnSpans(
    std::vector<StratifiedColumnSpan>& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
    double& drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);

void canonicalizeColumnSpans(
    StratifiedColumnSpanBucket& columnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    double& drainedSolidMassPerAreaKilogramsPerSquareMeterInOut,
    double& drainedCarrierFluidMassPerAreaKilogramsPerSquareMeterInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSoluteMassPerAreaKilogramsPerSquareMeterInOut);

// Packs per-column span containers into a flat CSR StratifiedMatterVolume with deterministic 1T == NT execution,
// reducing any canonicalization drains via compensated summation into drainedFluxesOut and cumulativeBoundaryFluxes.
[[nodiscard]] StratifiedMatterVolume buildStratifiedVolumeFromColumnSpans(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters,
    std::vector<std::vector<StratifiedColumnSpan>> perColumnSpans, const StratifiedContinuumMaterialCatalog& catalog,
    core::WorkQueue* workQueue = nullptr, StratifiedVolumeBoundaryFluxes* drainedFluxesOut = nullptr);

[[nodiscard]] StratifiedMatterVolume buildStratifiedVolumeFromColumnArena(
    std::uint32_t columnCountEast, std::uint32_t columnCountNorth, double columnSpacingMeters, double originEastMeters,
    double originNorthMeters, double basalElevationMeters, StratifiedColumnSpanArena& perColumnSpans,
    const StratifiedContinuumMaterialCatalog& catalog, core::WorkQueue* workQueue = nullptr);

// Returns a read-only span slice for a single column (eastIndex, northIndex).
[[nodiscard]] std::span<const StratifiedColumnSpan> getColumnSpans(const StratifiedMatterVolume& volume,
                                                                   std::uint32_t eastIndex,
                                                                   std::uint32_t northIndex) noexcept;

} // namespace derivean::engine::stratifiedContinuum
