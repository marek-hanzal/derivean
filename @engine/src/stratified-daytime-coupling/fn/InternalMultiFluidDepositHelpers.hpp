#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumMaterialCatalog.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-daytime-coupling/schema/CoupledDaytimeBoundaryFluxes.hpp"

#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

// Detached fragmented solid + pore fluid payload strictly partitioned by carrierFluidPropertyRowIndex (0..3)
// so incompatible carrier fluids (e.g. aqueous fluid vs. silicate melt) can never be transmuted during transport.
struct MultiFluidDetachedDeposit {
    double solidMassPerAreaKilogramsPerSquareMeter = 0.0;
    double solidVolumeDepthMeters = 0.0;
    std::array<double, stratifiedContinuum::solidConstituentEndMemberCount>
        constituentSolidMassPerAreaKilogramsPerSquareMeter{};
    std::uint32_t materialPropertyRowIndex = 0U;
    double weightedTemperatureSum = 0.0;
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows> fluidMassPerAreaByRowKilogramsPerSquareMeter{};
    std::array<std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>,
               stratifiedContinuum::maximumCarrierFluidRows>
        soluteMassPerAreaByFluidRowKilogramsPerSquareMeter{};

    [[nodiscard]] bool hasAnyMass() const noexcept;
    [[nodiscard]] double totalFluidMassPerAreaKilogramsPerSquareMeter() const noexcept;
};

struct TargetedColumnDeposit {
    // Non-finite targets the open-sky top of the column; finite resolves the matching multi-span air-interval floor.
    double targetFloorElevationMeters = std::numeric_limits<double>::infinity();
    MultiFluidDetachedDeposit deposit{};
};

[[nodiscard]] inline std::uint32_t clampCarrierFluidRowIndex(std::uint32_t carrierFluidRowIndex) noexcept {
    return carrierFluidRowIndex < stratifiedContinuum::maximumCarrierFluidRows
               ? carrierFluidRowIndex
               : static_cast<std::uint32_t>(stratifiedContinuum::maximumCarrierFluidRows - 1U);
}

void accumulateMultiFluidDetachedMatter(
    MultiFluidDetachedDeposit& deposit, const stratifiedContinuum::StratifiedColumnSpan& sourceSpan,
    double solidMassRemoved, double fluidMassRemoved,
    const std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& soluteMassRemoved) noexcept;

[[nodiscard]] MultiFluidDetachedDeposit scaleMultiFluidDetachedDeposit(const MultiFluidDetachedDeposit& source,
                                                                       double scaleFactor) noexcept;

void mergeMultiFluidDetachedDeposits(MultiFluidDetachedDeposit& target,
                                     const MultiFluidDetachedDeposit& source) noexcept;

void appendTargetedColumnDeposit(std::vector<TargetedColumnDeposit>& columnDeposits, double targetFloorElevationMeters,
                                 const MultiFluidDetachedDeposit& deposit);

[[nodiscard]] bool drainSpanSubThresholdTraceFluid(
    stratifiedContinuum::StratifiedColumnSpan& span,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut) noexcept;

void drainIncompatibleTraceFluidBeforeInfiltration(
    stratifiedContinuum::StratifiedColumnSpan& targetSpan, std::uint32_t incomingFluidRowIndex,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut) noexcept;

void depositMultiFluidTalusAtInsertionIndex(
    MultiFluidDetachedDeposit& deposit, stratifiedContinuum::StratifiedColumnSpanBucket& columnSpans,
    std::size_t insertionIndex, double basalElevationMeters, double ceilingCapElevationMeters,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, double& drainedSolidPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut);

void canonicalizeColumnSpansWithPerRowDrain(
    stratifiedContinuum::StratifiedColumnSpanBucket& columnSpans,
    const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog, double& drainedSolidPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, stratifiedContinuum::maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut);

void drainMultiFluidTraceFilmsAcrossVolume(stratifiedContinuum::StratifiedMatterVolume& volume,
                                           const stratifiedContinuum::StratifiedContinuumMaterialCatalog& catalog,
                                           std::uint32_t incomingRechargeFluidRowIndex, bool hasRechargeInflow,
                                           CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut) noexcept;

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
