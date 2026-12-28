#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

#include <cstdint>

namespace derivean::engine::stratifiedContinuum {

// Computes Steefel & Lasaga (1994, Am. J. Sci. 294(5):529-592, DOI 10.2475/ajs.294.5.529)
// temperature- and pressure-dependent equilibrium solute concentration C_eq(T, p) in kg/m^3.
[[nodiscard]] double computeReactiveEquilibriumConcentrationKilogramsPerCubicMeter(
    const ReactiveSoluteSpeciesRow& speciesRow, double temperatureKelvin, double porePressureMegapascals,
    double atmosphericPressureMegapascals) noexcept;

// Computes Arrhenius kinetic reaction rate constant k_m(T) in kg / (m^2 * s).
[[nodiscard]] double computeReactiveKineticRateKilogramsPerSquareMeterPerSecond(
    const ReactiveSoluteSpeciesRow& speciesRow, double temperatureKelvin) noexcept;

// Advances Steefel & Lasaga (1994) first-order transition-state mineral dissolution and diagenetic
// pore precipitation across all spans, opening explicit air voids when solid fraction drops below
// the granular skeleton percolation threshold, while tracking exact per-constituent transfers.
void advanceReactiveMineralTransfer(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                    const StratifiedEvolutionParameters& parameters, double stepDeltaSeconds,
                                    StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                    StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut,
                                    std::uint64_t& openedVoidSpanCountInOut);

} // namespace derivean::engine::stratifiedContinuum
