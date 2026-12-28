#pragma once

#include "stratified-continuum/fn/InternalPercolationFluxHelpers.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"

#include <cstdint>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

void selectAcceptedCarrierRowsAndTransferScales(
    const StratifiedMatterVolume& volume, const std::vector<PreparedSpanHydraulics>& hydraulics,
    const StratifiedContinuumMaterialCatalog& catalog, const StratifiedEvolutionParameters& parameters,
    double substepDeltaSeconds, std::vector<std::uint32_t>& acceptedCarrierRowForSpanOut,
    std::vector<double>& donorScaleFactorsOut, std::vector<double>& receiverScaleFactorsOut);

} // namespace derivean::engine::stratifiedContinuum::detail
