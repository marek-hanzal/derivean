#include "stratified-continuum/fn/AdvanceReactiveMineralTransfer.hpp"

#include "matter/fn/MaterialTotals.hpp"
#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalReactiveMineralHelpers.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>

namespace derivean::engine::stratifiedContinuum {

namespace {

void advanceSingleColumnReactiveTransfer(std::size_t columnIndex, const StratifiedMatterVolume& volume,
                                         const StratifiedContinuumMaterialCatalog& catalog, double stepDeltaSeconds,
                                         StratifiedColumnSpanBucket& updatedColumnSpansOut,
                                         StratifiedVolumeBoundaryFluxes& chunkBoundaryFluxInOut,
                                         StratifiedInternalPhaseTransfers& chunkPhaseTransfersInOut,
                                         std::uint64_t& chunkOpenedVoidCountInOut) {
    const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
    const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    const std::uint32_t speciesCount = std::min<std::uint32_t>(
        catalog.activeReactiveSoluteSpeciesCount, static_cast<std::uint32_t>(maximumReactiveSoluteSpeciesCount));

    updatedColumnSpansOut.clear();
    updatedColumnSpansOut.reserve(endOffset - beginOffset);
    double drainedSolidPerArea = 0.0;
    double drainedFluidPerArea = 0.0;
    std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolutePerArea{};

    bool anySpanModified = false;
    for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
        StratifiedColumnSpan span = volume.spans[spanIndex];
        SolidMatrixPropertyRow blendedSolidScratch{};
        const SolidMatrixPropertyRow& solidRow = resolveEffectiveSolidMatrixRow(span, catalog, blendedSolidScratch);
        const CarrierFluidPropertyRow& fluidRow = resolveCarrierFluidRow(catalog, span.carrierFluidPropertyRowIndex);
        const double thicknessMeters =
            std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
        const double fluidVolumeDepthMeters = span.poreFluid.carrierFluidMassKilogramsPerSquareMeter /
                                              std::max(fluidRow.fluidDensityKilogramsPerCubicMeter, 1.0);

        const bool hasReactiveFluid = fluidVolumeDepthMeters > minimumFluidVolumeDepthMeters &&
                                      static_cast<double>(span.poreFluid.saturationFraction) > 1.0e-6;
        if (hasReactiveFluid) {
            const double porePressureMegapascals =
                catalog.atmosphericPressureMegapascals +
                std::max(0.0, static_cast<double>(span.compressiveStressMegapascals)) * 0.35;
            for (std::uint32_t speciesIndex = 0U; speciesIndex < speciesCount; ++speciesIndex) {
                detail::applySpeciesKineticTransfer(span, solidRow, catalog, speciesIndex, thicknessMeters,
                                                    fluidVolumeDepthMeters, porePressureMegapascals, stepDeltaSeconds,
                                                    cellAreaSquareMeters, chunkPhaseTransfersInOut);
            }
            synchronizeSpanDerivedState(span, catalog);
            detail::expelExcessFluidFromReducedPoreSpace(span, catalog, thicknessMeters, drainedFluidPerArea,
                                                         drainedSolutePerArea);
            synchronizeSpanDerivedState(span, catalog);
            anySpanModified = true;
        }

        // Open an explicit free air void only when the span completely dissolves or settles vertically.
        if (static_cast<double>(span.porosityFraction) > solidRow.percolationCollapsePorosityThreshold ||
            span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
            anySpanModified = true;
            if (span.solidMassKilogramsPerSquareMeter <= minimumSolidMassKilogramsPerSquareMeter) {
                ++chunkOpenedVoidCountInOut;
                drainedSolidPerArea += std::max(0.0, span.solidMassKilogramsPerSquareMeter);
                drainedFluidPerArea += std::max(0.0, span.poreFluid.carrierFluidMassKilogramsPerSquareMeter);
                for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                    drainedSolutePerArea[speciesIndex] +=
                        std::max(0.0, span.poreFluid.dissolvedSoluteMassKilogramsPerSquareMeter[speciesIndex]);
                }
                continue;
            }
            const double remainingSolidVolume =
                span.solidMassKilogramsPerSquareMeter /
                std::max(static_cast<double>(span.effectiveSolidGrainDensityKilogramsPerCubicMeter), 1.0);
            const double settledThicknessMeters =
                std::max(remainingSolidVolume / (1.0 - defaultTalusPorosityFraction), minimumSpanThicknessMeters);
            if (settledThicknessMeters < thicknessMeters - verticalContactToleranceMeters) {
                ++chunkOpenedVoidCountInOut;
                span.topElevationMeters = span.bottomElevationMeters + settledThicknessMeters;
                span.cementationFraction = 0.0f;
                span.brittleDamageFraction = 1.0f;
                synchronizeSpanDerivedState(span, catalog);
                detail::expelExcessFluidFromReducedPoreSpace(span, catalog, settledThicknessMeters, drainedFluidPerArea,
                                                             drainedSolutePerArea);
                synchronizeSpanDerivedState(span, catalog);
            }
        }
        updatedColumnSpansOut.push_back(span);
    }

    if (anySpanModified) {
        canonicalizeColumnSpans(updatedColumnSpansOut, catalog, drainedSolidPerArea, drainedFluidPerArea,
                                drainedSolutePerArea);
    }
    chunkBoundaryFluxInOut.weatheredExportSolidMassKilograms += drainedSolidPerArea * cellAreaSquareMeters;
    chunkBoundaryFluxInOut.seepageOutflowCarrierFluidMassKilograms += drainedFluidPerArea * cellAreaSquareMeters;
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        chunkBoundaryFluxInOut.seepageOutflowSoluteMassKilograms[speciesIndex] +=
            drainedSolutePerArea[speciesIndex] * cellAreaSquareMeters;
    }
}

} // namespace

double computeReactiveEquilibriumConcentrationKilogramsPerCubicMeter(const ReactiveSoluteSpeciesRow& speciesRow,
                                                                     double temperatureKelvin,
                                                                     double porePressureMegapascals,
                                                                     double atmosphericPressureMegapascals) noexcept {
    const double deltaTemperature = temperatureKelvin - speciesRow.referenceTemperatureKelvin;
    const double deltaPressure = porePressureMegapascals - atmosphericPressureMegapascals;
    const double exponent = std::clamp(speciesRow.solubilityTemperatureSlopePerKelvin * deltaTemperature +
                                           speciesRow.solubilityPressureFactorPerMegapascal * deltaPressure,
                                       -maximumExponentMagnitude, maximumExponentMagnitude);
    const double rawConcentration =
        speciesRow.referenceEquilibriumConcentrationKilogramsPerCubicMeter * std::exp(exponent);
    return std::clamp(rawConcentration, 1.0e-6,
                      std::max(speciesRow.maximumSoluteConcentrationKilogramsPerCubicMeter, 1.0e-6));
}

double computeReactiveKineticRateKilogramsPerSquareMeterPerSecond(const ReactiveSoluteSpeciesRow& speciesRow,
                                                                  double temperatureKelvin) noexcept {
    const double boundedTemperature = std::max(temperatureKelvin, minimumTemperatureKelvin);
    const double referenceTemperature = std::max(speciesRow.referenceTemperatureKelvin, minimumTemperatureKelvin);
    const double exponent = std::clamp(-speciesRow.activationTemperatureKelvin *
                                           ((1.0 / boundedTemperature) - (1.0 / referenceTemperature)),
                                       -maximumExponentMagnitude, maximumExponentMagnitude);
    return std::max(0.0, speciesRow.referenceKineticRateKilogramsPerSquareMeterPerSecond * std::exp(exponent));
}

void advanceReactiveMineralTransfer(StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
                                    const StratifiedEvolutionParameters& parameters, double stepDeltaSeconds,
                                    StratifiedVolumeBoundaryFluxes& boundaryFluxesInOut,
                                    StratifiedInternalPhaseTransfers& internalPhaseTransfersInOut,
                                    std::uint64_t& openedVoidSpanCountInOut) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    if (columnCount == 0U || volume.spans.empty() || stepDeltaSeconds <= 0.0) {
        return;
    }

    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    const std::size_t chunkCount = detail::computeFluxReductionChunkCount(columnCount);
    workspace.chunkedSpansArena.resetForColumns(columnCount);
    workspace.chunkBoundaryFluxes.assign(chunkCount, StratifiedVolumeBoundaryFluxes{});
    workspace.chunkPhaseTransfers.assign(chunkCount, StratifiedInternalPhaseTransfers{});
    workspace.chunkEventCounts.assign(chunkCount, 0U);

    detail::runDeterministicIndexBatch(chunkCount, parameters.workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * detail::deterministicFluxReductionChunkColumns;
        const std::size_t endColumn =
            std::min(columnCount, beginColumn + detail::deterministicFluxReductionChunkColumns);
        StratifiedVolumeBoundaryFluxes chunkFlux{};
        StratifiedInternalPhaseTransfers chunkTransfers{};
        std::uint64_t chunkOpenedVoids = 0U;
        StratifiedColumnSpanBucket columnBucket{};
        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            advanceSingleColumnReactiveTransfer(columnIndex, volume, catalog, stepDeltaSeconds, columnBucket, chunkFlux,
                                                chunkTransfers, chunkOpenedVoids);
            workspace.chunkedSpansArena.appendColumnElements(chunkIndex, columnIndex, columnBucket.asSpan());
        }
        workspace.chunkBoundaryFluxes[chunkIndex] = chunkFlux;
        workspace.chunkPhaseTransfers[chunkIndex] = chunkTransfers;
        workspace.chunkEventCounts[chunkIndex] = chunkOpenedVoids;
    });

    detail::packChunkedColumnSpansIntoVolume(workspace.chunkedSpansArena, volume);
    detail::reduceColumnBoundaryFluxes(workspace.chunkBoundaryFluxes, boundaryFluxesInOut);
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> dissolvedSums{};
    std::array<world::CompensatedSum, maximumReactiveSoluteSpeciesCount> precipitatedSums{};
    for (std::size_t chunkIndex = 0U; chunkIndex < chunkCount; ++chunkIndex) {
        openedVoidSpanCountInOut += workspace.chunkEventCounts[chunkIndex];
        const auto& transfers = workspace.chunkPhaseTransfers[chunkIndex];
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            world::accumulate(dissolvedSums[speciesIndex], transfers.dissolvedSolidToSoluteMassKilograms[speciesIndex]);
            world::accumulate(precipitatedSums[speciesIndex],
                              transfers.precipitatedSoluteToSolidMassKilograms[speciesIndex]);
        }
    }
    for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
        internalPhaseTransfersInOut.dissolvedSolidToSoluteMassKilograms[speciesIndex] +=
            world::combined(dissolvedSums[speciesIndex]);
        internalPhaseTransfersInOut.precipitatedSoluteToSolidMassKilograms[speciesIndex] +=
            world::combined(precipitatedSums[speciesIndex]);
    }
}

} // namespace derivean::engine::stratifiedContinuum
