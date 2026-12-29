#include "stratified-daytime-coupling/fn/ImpactorSpanExcavation.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "stratified-daytime-coupling/constant/StratifiedDaytimeCouplingConstants.hpp"
#include "stratified-daytime-coupling/fn/CoupledSurfaceFlowHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalColumnDepositFinalizer.hpp"
#include "stratified-daytime-coupling/fn/InternalImpactorCavityHelpers.hpp"
#include "stratified-daytime-coupling/fn/InternalMultiFluidDepositHelpers.hpp"
#include "stratified-daytime-coupling/schema/DaytimeCouplingWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedDaytimeCoupling {

using namespace derivean::engine::stratifiedContinuum;

void applyImpactorSpanExcavation(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                 CoupledSurfaceFlowTarget* surfaceFlowTarget,
                                 const ImpactorExcavationSpecification& specification, core::WorkQueue* workQueue,
                                 CoupledDaytimeBoundaryFluxes& boundaryFluxesInOut,
                                 ImpactorExcavationDiagnostics& diagnosticsInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (columnCount == 0U || volume.spans.empty() || !(specification.transientCavityRadiusMeters > 0.0) ||
        !(specification.transientCavityDepthMeters > 0.0)) {
        return;
    }

    const double cavityRadius = specification.transientCavityRadiusMeters;
    const double cavityDepth = specification.transientCavityDepthMeters;
    const double rimOuterRadius = cavityRadius * std::max(specification.ejectaRimOuterRadiusMultiplier, 1.0);
    const double fractureOuterRadius = cavityRadius * std::max(specification.subCraterFractureRadiusMultiplier, 1.0);
    const double peakShockDamage = std::clamp(specification.peakShockDamageFraction, 0.0, 1.0);
    const double thermalHeating = std::max(0.0, specification.impactThermalHeatingKelvin);
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const double referenceElevationMeters = detail::sampleImpactReferenceElevationMeters(volume, specification);

    auto& continuumWorkspace = stratifiedContinuum::detail::acquireStratifiedContinuumStepWorkspace();
    auto& daytimeWorkspace = detail::acquireDaytimeCouplingWorkspace();
    continuumWorkspace.chunkedSpansArena.resetForColumns(columnCount);
    const std::size_t chunkCount = continuumWorkspace.chunkedSpansArena.activeChunkCount;
    daytimeWorkspace.columnTouched.assign(columnCount, 0U);
    daytimeWorkspace.columnExcavated.assign(columnCount, 0U);
    std::vector<detail::MultiFluidDetachedDeposit> excavatedByColumn(columnCount);
    std::vector<double> rimWeights(columnCount, 0.0);
    auto& columnTouched = daytimeWorkspace.columnTouched;
    auto& columnExcavated = daytimeWorkspace.columnExcavated;

    // Phase 1: Parallel Multi-Span RLE paraboloidal cavity clipping and sub-crater shock fracturing.
    stratifiedContinuum::detail::runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicChunkColumns);
        StratifiedColumnSpanBucket updatedColumnSpans{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            const auto eastIndex = static_cast<std::uint32_t>(columnIndex % volume.columnCountEast);
            const auto northIndex = static_cast<std::uint32_t>(columnIndex / volume.columnCountEast);
            const double columnEastMeters =
                volume.originEastMeters + (static_cast<double>(eastIndex) + 0.5) * volume.columnSpacingMeters;
            const double columnNorthMeters =
                volume.originNorthMeters + (static_cast<double>(northIndex) + 0.5) * volume.columnSpacingMeters;
            const double radialDistance = std::hypot(columnEastMeters - specification.impactCenterEastMeters,
                                                     columnNorthMeters - specification.impactCenterNorthMeters);

            updatedColumnSpans.clear();
            updatedColumnSpans.reserve(endOffset - beginOffset);

            if (radialDistance < cavityRadius) {
                columnTouched[columnIndex] = 1U;
                const double normalizedRadius = radialDistance / cavityRadius;
                const double cavityFloorMeters =
                    referenceElevationMeters - cavityDepth * (1.0 - normalizedRadius * normalizedRadius);
                bool anyExcavated = false;
                detail::clipColumnSpansAgainstParaboloidalCavity(
                    volume, beginOffset, endOffset, cavityFloorMeters, cavityDepth, peakShockDamage, thermalHeating,
                    catalog, updatedColumnSpans, excavatedByColumn[columnIndex], anyExcavated);
                if (anyExcavated) {
                    columnExcavated[columnIndex] = 1U;
                }
                continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                          updatedColumnSpans.asSpan());
                continue;
            }

            updatedColumnSpans.assignRange(volume.spans.begin() + static_cast<std::ptrdiff_t>(beginOffset),
                                           volume.spans.begin() + static_cast<std::ptrdiff_t>(endOffset));
            if (radialDistance <= rimOuterRadius && rimOuterRadius > cavityRadius) {
                rimWeights[columnIndex] =
                    std::pow(cavityRadius / radialDistance, defaultImpactorEjectaBlanketPowerExponent);
                columnTouched[columnIndex] = 1U;
            }
            if (radialDistance <= fractureOuterRadius && fractureOuterRadius > cavityRadius) {
                const double decayFraction =
                    1.0 - (radialDistance - cavityRadius) / (fractureOuterRadius - cavityRadius);
                const double rimDamage = peakShockDamage * 0.5 * std::clamp(decayFraction, 0.0, 1.0);
                if (rimDamage > 0.0) {
                    columnTouched[columnIndex] = 1U;
                    for (StratifiedColumnSpan& span : updatedColumnSpans) {
                        span.brittleDamageFraction = static_cast<float>(
                            std::clamp(static_cast<double>(span.brittleDamageFraction) + rimDamage, 0.0, 1.0));
                        synchronizeSpanDerivedState(span, catalog);
                    }
                }
            }
            continuumWorkspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex,
                                                                      updatedColumnSpans.asSpan());
        }
    });

    // Deterministic Neumaier-compensated reduction of per-fluid-row excavated mass and full-annulus rim weights.
    world::CompensatedSum totalSolidPerAreaSum{};
    world::CompensatedSum totalSolidVolumeSum{};
    std::array<world::CompensatedSum, solidConstituentEndMemberCount> totalConstituentSolidSums{};
    world::CompensatedSum totalWeightedTemperatureSum{};
    std::array<world::CompensatedSum, maximumCarrierFluidRows> totalFluidPerAreaByRowSums{};
    std::array<std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount>, maximumCarrierFluidRows>
        totalSolutePerAreaByFluidRowSums{};
    world::CompensatedSum inTileRimWeightSum{};
    std::uint32_t dominantSolidMaterialRow = 0U;
    double largestSolidContribution = 0.0;
    std::uint64_t excavatedColumnCount = 0U;
    std::uint64_t rimDepositColumnCount = 0U;

    for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
        if (rimWeights[columnIndex] > 0.0) {
            world::accumulate(inTileRimWeightSum, rimWeights[columnIndex]);
            ++rimDepositColumnCount;
        }
        if (columnExcavated[columnIndex] == 0U || !excavatedByColumn[columnIndex].hasAnyMass()) {
            continue;
        }
        ++excavatedColumnCount;
        const auto& payload = excavatedByColumn[columnIndex];
        if (payload.solidMassPerAreaKilogramsPerSquareMeter > largestSolidContribution) {
            largestSolidContribution = payload.solidMassPerAreaKilogramsPerSquareMeter;
            dominantSolidMaterialRow = payload.materialPropertyRowIndex;
        }
        world::accumulate(totalSolidPerAreaSum, payload.solidMassPerAreaKilogramsPerSquareMeter);
        world::accumulate(totalSolidVolumeSum, payload.solidVolumeDepthMeters);
        for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
            world::accumulate(totalConstituentSolidSums[constituentIndex],
                              payload.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex]);
        }
        world::accumulate(totalWeightedTemperatureSum, payload.weightedTemperatureSum);
        for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
            world::accumulate(totalFluidPerAreaByRowSums[rowIndex],
                              payload.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex]);
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                world::accumulate(totalSolutePerAreaByFluidRowSums[rowIndex][speciesIndex],
                                  payload.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex]);
            }
        }
    }

    detail::MultiFluidDetachedDeposit totalExcavatedPayload{};
    totalExcavatedPayload.materialPropertyRowIndex = dominantSolidMaterialRow;
    totalExcavatedPayload.solidMassPerAreaKilogramsPerSquareMeter = world::combined(totalSolidPerAreaSum);
    totalExcavatedPayload.solidVolumeDepthMeters = world::combined(totalSolidVolumeSum);
    for (std::size_t constituentIndex = 0U; constituentIndex < solidConstituentEndMemberCount; ++constituentIndex) {
        totalExcavatedPayload.constituentSolidMassPerAreaKilogramsPerSquareMeter[constituentIndex] =
            world::combined(totalConstituentSolidSums[constituentIndex]);
    }
    const double meanEjectaTemperatureKelvin =
        totalExcavatedPayload.solidMassPerAreaKilogramsPerSquareMeter > 0.0
            ? (world::combined(totalWeightedTemperatureSum) /
                   totalExcavatedPayload.solidMassPerAreaKilogramsPerSquareMeter +
               thermalHeating)
            : (defaultAmbientAirTemperatureKelvin + thermalHeating);
    totalExcavatedPayload.weightedTemperatureSum =
        totalExcavatedPayload.solidMassPerAreaKilogramsPerSquareMeter * meanEjectaTemperatureKelvin;
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        totalExcavatedPayload.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] =
            world::combined(totalFluidPerAreaByRowSums[rowIndex]);
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            totalExcavatedPayload.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] =
                world::combined(totalSolutePerAreaByFluidRowSums[rowIndex][speciesIndex]);
        }
    }

    const double inTileRimWeight = world::combined(inTileRimWeightSum);
    const double fullAnnulusRimWeight =
        std::max(inTileRimWeight,
                 detail::computeFullAnnulusMeloshRimWeight(volume, specification, cavityRadius, rimOuterRadius));
    const double baseRimRetentionFraction =
        fullAnnulusRimWeight > 0.0 ? (1.0 - std::clamp(specification.escapedEjectaFraction, 0.0, 1.0)) : 0.0;

    daytimeWorkspace.incomingDeposits.resetForColumns(columnCount);
    auto& rimDepositsByColumn = daytimeWorkspace.incomingDeposits;
    world::CompensatedSum depositedShareSum{};
    if (baseRimRetentionFraction > 0.0 && inTileRimWeight > 0.0 && totalExcavatedPayload.hasAnyMass()) {
        for (std::size_t columnIndex = 0U; columnIndex < columnCount; ++columnIndex) {
            if (!(rimWeights[columnIndex] > 0.0)) {
                continue;
            }
            const double share = baseRimRetentionFraction * (rimWeights[columnIndex] / fullAnnulusRimWeight);
            world::accumulate(depositedShareSum, share);
            rimDepositsByColumn.append(columnIndex, std::numeric_limits<double>::infinity(),
                                       detail::scaleMultiFluidDetachedDeposit(totalExcavatedPayload, share));
        }
    }
    const double actualDepositedRimFraction = std::clamp(world::combined(depositedShareSum), 0.0, 1.0);
    const double effectiveEscapeFraction = std::max(0.0, 1.0 - actualDepositedRimFraction);

    const auto finalized = detail::finalizeTouchedColumnDepositsAndPack(
        volume, catalog, continuumWorkspace.chunkedSpansArena, continuumWorkspace.secondaryChunkedSpansArena,
        &rimDepositsByColumn, columnTouched, workQueue);
    const double excavatedSolidKilograms =
        totalExcavatedPayload.solidMassPerAreaKilogramsPerSquareMeter * cellAreaSquareMeters;
    const double escapedSolidKilograms =
        excavatedSolidKilograms * effectiveEscapeFraction + finalized.drainedSolidMassKilograms;
    boundaryFluxesInOut.impactorEscapeSolidMassKilograms += escapedSolidKilograms;
    for (std::size_t rowIndex = 0U; rowIndex < maximumCarrierFluidRows; ++rowIndex) {
        const double escapedRowFluidKilograms =
            totalExcavatedPayload.fluidMassPerAreaByRowKilogramsPerSquareMeter[rowIndex] * effectiveEscapeFraction *
            cellAreaSquareMeters;
        boundaryFluxesInOut.impactorEscapeCarrierFluidMassKilograms += escapedRowFluidKilograms;
        boundaryFluxesInOut.impactorEscapeFluidMassByRowKilograms[rowIndex] += escapedRowFluidKilograms;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            boundaryFluxesInOut.impactorEscapeSoluteMassKilograms[speciesIndex] +=
                totalExcavatedPayload.soluteMassPerAreaByFluidRowKilogramsPerSquareMeter[rowIndex][speciesIndex] *
                effectiveEscapeFraction * cellAreaSquareMeters;
        }
    }
    detail::appendDrainedFluidAndSolutesToExternalSeepage(boundaryFluxesInOut, finalized);

    diagnosticsInOut.excavatedColumnCount += excavatedColumnCount;
    diagnosticsInOut.rimDepositColumnCount += (actualDepositedRimFraction > 0.0 ? rimDepositColumnCount : 0U);
    diagnosticsInOut.excavatedSolidMassKilograms += excavatedSolidKilograms;
    diagnosticsInOut.depositedRimSolidMassKilograms +=
        std::max(0.0, excavatedSolidKilograms * actualDepositedRimFraction - finalized.drainedSolidMassKilograms);
    diagnosticsInOut.escapedSolidMassKilograms += escapedSolidKilograms;

    if (specification.synchronizeCoupledSurfaceFlowBeds) {
        synchronizeSurfaceFlowBedElevations(volume, surfaceFlowTarget);
    }
}

} // namespace derivean::engine::stratifiedDaytimeCoupling
