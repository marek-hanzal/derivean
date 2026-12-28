#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

namespace derivean::engine::stratifiedContinuum {

// Computes the exact analytical 1D steady Darcy volumetric flux (m/s) across two series porous layers
// of thickness h1, h2 and intrinsic permeabilities k1, k2 driven by hydraulic head drop deltaHeadMeters.
[[nodiscard]] double computeAnalyticalLayeredDarcyFluxMetersPerSecond(
    double firstThicknessMeters, double firstPermeabilitySquareMeters, double secondThicknessMeters,
    double secondPermeabilitySquareMeters, double fluidDensityKilogramsPerCubicMeter,
    double dynamicViscosityPascalSeconds, double gravityMetersPerSecondSquared,
    double hydraulicHeadDropMeters) noexcept;

// Advances Darcy-Richards unsaturated percolation, upward capillary imbibition, perched retention,
// exposed-face seepage/evaporation, advective solute transport, and thermal pore-fluid solidification
// over one substep with bitwise 1T == NT determinism and exact per-constituent conservation.
void advanceUnsaturatedPercolationSubstep(StratifiedMatterVolume& volume,
                                          const StratifiedContinuumMaterialCatalog& catalog,
                                          const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                          StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                          StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut);

} // namespace derivean::engine::stratifiedContinuum
