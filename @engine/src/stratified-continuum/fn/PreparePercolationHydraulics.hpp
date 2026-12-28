#pragma once

#include "stratified-continuum/fn/InternalPercolationFluxHelpers.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedInternalPhaseTransfers.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"

#include <array>
#include <cstddef>
#include <vector>

namespace derivean::engine::stratifiedContinuum::detail {

void prepareColumnPercolationHydraulics(std::size_t columnIndex, const StratifiedMatterVolume& volume,
                                        const StratifiedContinuumMaterialCatalog& catalog,
                                        const StratifiedEvolutionParameters& parameters,
                                        std::vector<PreparedSpanHydraulics>& hydraulics) noexcept;

void computeSpanRawBoundaryRates(std::size_t spanIndex, const StratifiedMatterVolume& volume,
                                 const PreparedSpanHydraulics& state, const StratifiedContinuumMaterialCatalog& catalog,
                                 const StratifiedEvolutionParameters& parameters, double substepDeltaSeconds,
                                 double& rawRechargeVolumeDepthOut, double& rawRechargeMassOut,
                                 double& rawSeepageMassOut, double& rawEvaporationMassOut) noexcept;

void applyPoreFluidThermalSolidification(StratifiedColumnSpan& span, const StratifiedContinuumMaterialCatalog& catalog,
                                         double substepDeltaSeconds, double cellAreaSquareMeters,
                                         StratifiedInternalPhaseTransfers& localPhaseTransfersInOut,
                                         StratifiedVolumeBoundaryFluxes& localBoundaryFluxesInOut) noexcept;

void applyFixedBasalFluidTableBoundary(StratifiedColumnSpan& span, const PreparedSpanHydraulics& state,
                                       const StratifiedContinuumMaterialCatalog& catalog, double cellAreaSquareMeters,
                                       StratifiedVolumeBoundaryFluxes& localBoundaryFluxesInOut) noexcept;

} // namespace derivean::engine::stratifiedContinuum::detail
