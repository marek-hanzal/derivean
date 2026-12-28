#pragma once

#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedSpanStressSummary.hpp"
#include "stratified-continuum/schema/StratifiedVolumeBoundaryFluxes.hpp"

#include <cstdint>
#include <span>

namespace derivean::engine::stratifiedContinuum {

// Applies Bruthans et al. (2014) exponential stress-controlled recession on exposed basal and lateral faces,
// followed by deterministic cantilever/bridge overhang collapse depositing 100% conserved fragmented talus
// onto the underlying floor span.
void applyStressControlledWeatheringAndCollapse(StratifiedMatterVolume& volume,
                                                std::span<const StratifiedSpanStressSummary> stressSummaries,
                                                const StratifiedContinuumMaterialCatalog& catalog,
                                                const StratifiedEvolutionParameters& parameters,
                                                double stepDeltaSeconds,
                                                StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                                std::uint64_t& collapsedSpanCountInOut);

} // namespace derivean::engine::stratifiedContinuum
