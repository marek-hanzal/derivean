#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionStepReport.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"

namespace derivean::engine::stratifiedContinuum {

// Advances one full coupled physical step on StratifiedMatterVolume (Darcy-Richards percolation +
// pore-fluid solidification -> Steefel-Lasaga reactive mineral transfer -> Bruthans stress-arching ->
// stress-controlled weathering & cantilever/bridge collapse). Checks mass conservation on every
// physically distinct substage and across the complete interval; rejects violating steps and retains
// the last valid committed volume unchanged.
[[nodiscard]] StratifiedEvolutionStepReport advanceStratifiedContinuumStep(
    StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
    const StratifiedEvolutionParameters& parameters);

// Same coupled physical step mutating an already-cloned candidate volume directly (avoiding a
// redundant deep copy when the caller already owns rollback state and discards candidateVolume on rejection).
[[nodiscard]] StratifiedEvolutionStepReport advanceStratifiedContinuumStepOnCandidate(
    StratifiedMatterVolume& candidateVolume, const StratifiedContinuumMaterialCatalog& catalog,
    const StratifiedEvolutionParameters& parameters);

} // namespace derivean::engine::stratifiedContinuum
