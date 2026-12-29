#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"

#include <algorithm>
#include <cmath>

namespace derivean::engine::stratifiedDaytimeCoupling::detail {

using namespace derivean::engine::stratifiedContinuum;

bool MultiFluidDetachedDeposit::hasAnyMass() const noexcept {
    if (solidMassPerAreaKilogramsPerSquareMeter > 0.0) {
        return true;
    }
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        if (fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] > 0.0) {
            return true;
        }
        for (const double soluteMass : soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex]) {
            if (soluteMass > 0.0) {
                return true;
            }
        }
    }
    return false;
}

double MultiFluidDetachedDeposit::totalFluidMassPerAreaKilogramsPerSquareMeter() const noexcept {
    double sum = 0.0;
    for (const double fluidMass : fluidMassPerAreaByRowKilogramsPerSquareMeter) {
        sum += fluidMass;
    }
    return sum;
}

void accumulateMultiFluidDetachedMatter(
    MultiFluidDetachedDeposit& deposit, const StratifiedColumnSpan& sourceSpan, double solidMassRemoved,
    double fluidMassRemoved, const std::array<double, maximumReactiveSoluteSpeciesCount>& soluteMassRemoved) noexcept {
    const double boundedSolid = std::max(0.0, solidMassRemoved);
    const double boundedFluid = std::max(0.0, fluidMassRemoved);
    bool hasSolute = false;
    for (const double soluteMass : soluteMassRemoved) {
        if (soluteMass > 0.0) {
            hasSolute = true;
            break;
        }
    }
    if (boundedSolid <= 0.0 && boundedFluid <= 0.0 && !hasSolute) {
        return;
    }
    const double sourceDensity =
        std::max(static_cast<double>(sourceSpan.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
    if (boundedSolid > deposit.solidMassPerAreaKilogramsPerSquareMeter) {
        deposit.materialPropertyRowIndex = sourceSpan.materialPropertyRowIndex;
    }
    deposit.solidMassPerAreaKilogramsPerSquareMeter += boundedSolid;
    deposit.solidVolumeDepthMeters += boundedSolid / sourceDensity;
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        deposit.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] +=
            boundedSolid * sourceSpan.constituentSolidMassFractions[constituentIndex];
    }
    deposit.weightedTemperatureSum += boundedSolid * static_cast<double>(sourceSpan.temperatureKelvin);
    const std::uint32_t fluidRow = clampCarrierFluidRowIndex(sourceSpan.carrierFluidPropertyRowIndex);
    deposit.fluidMassPerAreaByRowKilogramsPerSquareMeter[fluidRow] += boundedFluid;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        deposit.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[fluidRow][speciesIndex] +=
            std::max(0.0, soluteMassRemoved[speciesIndex]);
    }
}

MultiFluidDetachedDeposit scaleMultiFluidDetachedDeposit(const MultiFluidDetachedDeposit& source,
                                                         double scaleFactor) noexcept {
    MultiFluidDetachedDeposit scaled{};
    const double boundedScale = std::max(0.0, scaleFactor);
    scaled.materialPropertyRowIndex = source.materialPropertyRowIndex;
    scaled.solidMassPerAreaKilogramsPerSquareMeter = source.solidMassPerAreaKilogramsPerSquareMeter * boundedScale;
    scaled.solidVolumeDepthMeters = source.solidVolumeDepthMeters * boundedScale;
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        scaled.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] =
            source.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] * boundedScale;
    }
    scaled.weightedTemperatureSum = source.weightedTemperatureSum * boundedScale;
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        scaled.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] =
            source.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] * boundedScale;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            scaled.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] =
                source.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] * boundedScale;
        }
    }
    return scaled;
}

void mergeMultiFluidDetachedDeposits(MultiFluidDetachedDeposit& target,
                                     const MultiFluidDetachedDeposit& source) noexcept {
    if (!source.hasAnyMass()) {
        return;
    }
    if (source.solidMassPerAreaKilogramsPerSquareMeter > target.solidMassPerAreaKilogramsPerSquareMeter) {
        target.materialPropertyRowIndex = source.materialPropertyRowIndex;
    }
    target.solidMassPerAreaKilogramsPerSquareMeter += source.solidMassPerAreaKilogramsPerSquareMeter;
    target.solidVolumeDepthMeters += source.solidVolumeDepthMeters;
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        target.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] +=
            source.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex];
    }
    target.weightedTemperatureSum += source.weightedTemperatureSum;
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        target.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] +=
            source.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            target.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] +=
                source.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex];
        }
    }
}

void appendTargetedColumnDeposit(std::vector<TargetedColumnDeposit>& columnDeposits, double targetFloorElevationMeters,
                                 const MultiFluidDetachedDeposit& deposit) {
    if (!deposit.hasAnyMass()) {
        return;
    }
    const bool targetIsFinite = std::isfinite(targetFloorElevationMeters);
    for (auto& existing : columnDeposits) {
        const bool existingIsFinite = std::isfinite(existing.targetFloorElevationMeters);
        if ((!targetIsFinite && !existingIsFinite) ||
            (targetIsFinite && existingIsFinite &&
             std::abs(existing.targetFloorElevationMeters - targetFloorElevationMeters) <=
                 verticalContactToleranceMeters * 10.0)) {
            mergeMultiFluidDetachedDeposits(existing.deposit, deposit);
            return;
        }
    }
    columnDeposits.push_back(TargetedColumnDeposit{
        .targetFloorElevationMeters = targetFloorElevationMeters,
        .deposit = deposit,
    });
}

bool drainSpanSubThresholdTraceFluid(
    StratifiedColumnSpan& span, const StratifiedContinuumMaterialCatalog& catalog,
    std::array<double, maximumCarrierFluidRows>& drainedFluidByRowPerAreaInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& drainedSolutesPerAreaInOut) noexcept {
    const std::uint32_t rowIndex = clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex);
    const auto& fluidRow = resolveCarrierFluidRow(catalog, rowIndex);
    const double fluidDepthMeters = std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter) /
                                    std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);
    if (fluidDepthMeters > minimumFluidVolumeDepthMeters) {
        return false;
    }
    bool drainedAny = false;
    if (span.poreFluid.carrierFluidMassKilogramsPerSquareMeter > 0.0) {
        drainedFluidByRowPerAreaInOut[rowIndex] += span.poreFluid.carrierFluidMassKilogramsPerSquareMeter;
        span.poreFluid.carrierFluidMassKilogramsPerSquareMeter = 0.0;
        drainedAny = true;
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        if (span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] > 0.0) {
            drainedSolutesPerAreaInOut[speciesIndex] +=
                span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex];
            span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex] = 0.0;
            drainedAny = true;
        }
    }
    return drainedAny;
}

void drainMultiFluidTraceFilmsAcrossVolume(StratifiedMatterVolume& volume,
                                           const StratifiedContinuumMaterialCatalog& catalog,
                                           std::uint32_t incomingRechargeFluidRowIndex, bool hasRechargeInflow,
                                           CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut) noexcept {
    std::uint32_t fluidRowMask =
        hasRechargeInflow ? (1U << clampCarrierFluidRowIndex(incomingRechargeFluidRowIndex)) : 0U;
    for (const auto& span : volume.spans) {
        fluidRowMask |= (1U << clampCarrierFluidRowIndex(span.carrierFluidPropertyRowIndex));
    }
    if ((fluidRowMask & (fluidRowMask - 1U)) == 0U) {
        return;
    }

    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    std::array<world::CompensatedSum, maximumCarrierFluidRows> drainedFluidByRowSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> drainedSoluteSums{};
    for (auto& span : volume.spans) {
        std::array<double, maximumCarrierFluidRows> localDrainedFluid{};
        std::array<double, maximumReactiveSoluteSpeciesCount> localDrainedSolutes{};
        if (drainSpanSubThresholdTraceFluid(span, catalog, localDrainedFluid, localDrainedSolutes)) {
            synchronizeSpanDerivedState(span, catalog);
            for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
                world::accumulate(drainedFluidByRowSums[rowIndex], localDrainedFluid[rowIndex] * cellAreaSquareMeters);
            }
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(drainedSoluteSums[speciesIndex],
                                  localDrainedSolutes[speciesIndex] * cellAreaSquareMeters);
            }
        }
    }
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        const double drainedKilograms = world::combined(drainedFluidByRowSums[rowIndex]);
        boundaryFluxesInOut.externalSeepageOutflowFluidMassKilograms += drainedKilograms;
        boundaryFluxesInOut.externalSeepageOutflowFluidMassByRowKilograms[rowIndex] += drainedKilograms;
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        boundaryFluxesInOut.externalSeepageOutflowSoluteMassKilograms[speciesIndex] +=
            world::combined(drainedSoluteSums[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling::detail
