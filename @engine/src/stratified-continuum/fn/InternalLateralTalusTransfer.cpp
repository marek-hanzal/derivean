#include "stratified-continuum/fn/InternalLateralTalusTransfer.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/StratifiedVolumeOperations.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <optional>

namespace derivean::engine::stratifiedContinuum::detail {

namespace {

[[nodiscard]] std::optional<std::size_t> tryResolveCardinalNeighborColumn(
    std::size_t columnIndex, std::size_t directionIndex, const StratifiedMatterVolume& volume) noexcept {
    const auto [deltaEast, deltaNorth] = cardinalNeighborOffsets[directionIndex];
    const std::int64_t neighborEast = static_cast<std::int64_t>(columnIndex % volume.columnCountEast) + deltaEast;
    const std::int64_t neighborNorth = static_cast<std::int64_t>(columnIndex / volume.columnCountEast) + deltaNorth;
    if (neighborEast < 0 || neighborNorth < 0 || neighborEast >= static_cast<std::int64_t>(volume.columnCountEast) ||
        neighborNorth >= static_cast<std::int64_t>(volume.columnCountNorth)) {
        return std::nullopt;
    }
    return static_cast<std::size_t>(neighborNorth) * static_cast<std::size_t>(volume.columnCountEast) +
           static_cast<std::size_t>(neighborEast);
}

} // namespace

void emitLateralWallTalusToExposedNeighbors(
    std::size_t columnIndex, const StratifiedColumnSpan& span, const StratifiedMatterVolume& volume,
    double removedSolid, double removedFluid,
    const std::array<double, maximumReactiveSoluteSpeciesCount>& removedSolutes,
    std::array<DirectionalLateralTalusDrop, 4U>& emittedLateralDropsOut, double& fallbackExportSolidInOut,
    double& fallbackExportFluidInOut,
    std::array<double, maximumReactiveSoluteSpeciesCount>& fallbackExportSolutesInOut) noexcept {
    const double thicknessMeters =
        std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
    std::array<double, 4U> exposedWeights{};
    std::array<double, 4U> lowestUncoveredElevations{};
    lowestUncoveredElevations.fill(span.bottomElevationMeters);
    double totalExposedWeight = 0.0;
    for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
        if (!tryResolveCardinalNeighborColumn(columnIndex, directionIndex, volume).has_value()) {
            continue;
        }
        const auto [deltaEast, deltaNorth] = cardinalNeighborOffsets[directionIndex];
        double coveredHeight = 0.0;
        double scanCursorMeters = span.bottomElevationMeters;
        bool foundUncoveredElevation = false;
        forEachOverlappingNeighborSpan(
            columnIndex, span, volume, deltaEast, deltaNorth, [&](std::size_t neighborSpanIndex, double overlapHeight) {
                coveredHeight += overlapHeight;
                const StratifiedColumnSpan& neighborSpan = volume.spans[neighborSpanIndex];
                const double overlapBottom = std::max(span.bottomElevationMeters, neighborSpan.bottomElevationMeters);
                const double overlapTop = std::min(span.topElevationMeters, neighborSpan.topElevationMeters);
                if (!foundUncoveredElevation && overlapBottom > scanCursorMeters + verticalContactToleranceMeters) {
                    lowestUncoveredElevations[directionIndex] = scanCursorMeters;
                    foundUncoveredElevation = true;
                }
                scanCursorMeters = std::max(scanCursorMeters, overlapTop);
            });
        if (!foundUncoveredElevation && scanCursorMeters + verticalContactToleranceMeters < span.topElevationMeters) {
            lowestUncoveredElevations[directionIndex] = scanCursorMeters;
        }
        exposedWeights[directionIndex] = std::max(0.0, thicknessMeters - coveredHeight);
        totalExposedWeight += exposedWeights[directionIndex];
    }
    if (totalExposedWeight <= verticalContactToleranceMeters) {
        fallbackExportSolidInOut += removedSolid;
        fallbackExportFluidInOut += removedFluid;
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            fallbackExportSolutesInOut[speciesIndex] += removedSolutes[speciesIndex];
        }
        return;
    }
    for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
        if (exposedWeights[directionIndex] <= 0.0) {
            continue;
        }
        const double share = exposedWeights[directionIndex] / totalExposedWeight;
        std::array<double, maximumReactiveSoluteSpeciesCount> shareSolutes{};
        for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
            shareSolutes[speciesIndex] = removedSolutes[speciesIndex] * share;
        }
        accumulateDetachedMatter(emittedLateralDropsOut[directionIndex].deposit, span, removedSolid * share,
                                 removedFluid * share, shareSolutes);
        emittedLateralDropsOut[directionIndex].dropElevationMeters = std::min(
            emittedLateralDropsOut[directionIndex].dropElevationMeters, lowestUncoveredElevations[directionIndex]);
    }
}

void gatherAndCanonicalizeLateralTalus(
    const StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog, core::WorkQueue* workQueue,
    const std::vector<std::array<DirectionalLateralTalusDrop, 4U>>& emittedLateralDrops,
    const StratifiedColumnSpanArena& inputChunkedSpans, StratifiedColumnSpanArena& outputChunkedSpans,
    std::vector<StratifiedVolumeBoundaryFluxes>& chunkFluxes, std::vector<std::uint8_t>& chunkMutatedFlags) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    outputChunkedSpans.resetForColumns(columnCount);
    const std::size_t chunkCount = outputChunkedSpans.activeChunkCount;
    const double cellAreaSquareMeters = volume.columnSpacingMeters * volume.columnSpacingMeters;
    constexpr std::array<std::size_t, 4U> oppositeDirectionIndices{1U, 0U, 3U, 2U};

    runDeterministicIndexBatch(chunkCount, workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * deterministicFluxReductionChunkColumns;
        const std::size_t endColumn = std::min(columnCount, beginColumn + deterministicFluxReductionChunkColumns);
        StratifiedVolumeBoundaryFluxes& chunkFlux = chunkFluxes[chunkIndex];
        bool chunkMutated = chunkMutatedFlags[chunkIndex] != 0U;
        const auto& inputChunk = inputChunkedSpans.chunkElements[chunkIndex];
        std::size_t readCursor = 0U;
        StratifiedColumnSpanBucket spans{};

        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t inputCount = inputChunkedSpans.columnElementCounts[columnIndex];
            spans.assignRange(inputChunk.begin() + static_cast<std::ptrdiff_t>(readCursor),
                              inputChunk.begin() + static_cast<std::ptrdiff_t>(readCursor + inputCount));
            readCursor += inputCount;
            double drainedSolidPerArea = 0.0;
            double drainedFluidPerArea = 0.0;
            std::array<double, maximumReactiveSoluteSpeciesCount> drainedSolutePerArea{};
            for (std::size_t directionIndex = 0U; directionIndex < 4U; ++directionIndex) {
                const std::optional<std::size_t> neighborColumn =
                    tryResolveCardinalNeighborColumn(columnIndex, directionIndex, volume);
                if (!neighborColumn.has_value()) {
                    continue;
                }
                DirectionalLateralTalusDrop incoming =
                    emittedLateralDrops[*neighborColumn][oppositeDirectionIndices[directionIndex]];
                if (!incoming.deposit.hasAnyMass()) {
                    continue;
                }
                chunkMutated = true;
                std::size_t insertIndex = 0U;
                while (insertIndex < spans.size() &&
                       (spans[insertIndex].topElevationMeters <=
                            incoming.dropElevationMeters + verticalContactToleranceMeters ||
                        (isUnconsolidatedTalusSpan(spans[insertIndex]) &&
                         spans[insertIndex].bottomElevationMeters <=
                             incoming.dropElevationMeters + verticalContactToleranceMeters))) {
                    ++insertIndex;
                }
                const double ceilingCap = (insertIndex < spans.size()) ? spans[insertIndex].bottomElevationMeters
                                                                       : std::numeric_limits<double>::infinity();
                depositTalusAtInsertionIndex(incoming.deposit, spans, insertIndex, volume.basalElevationMeters,
                                             ceilingCap, catalog, drainedSolidPerArea, drainedFluidPerArea,
                                             drainedSolutePerArea);
            }
            canonicalizeColumnSpans(spans, catalog, drainedSolidPerArea, drainedFluidPerArea, drainedSolutePerArea);
            if (spans.size() != inputCount || drainedSolidPerArea > 0.0 || drainedFluidPerArea > 0.0) {
                chunkMutated = true;
            }
            outputChunkedSpans.appendColumnElements(chunkIndex, columnIndex, spans.asSpan());
            chunkFlux.weatheredExportSolidMassKilograms += drainedSolidPerArea * cellAreaSquareMeters;
            chunkFlux.seepageOutflowCarrierFluidMassKilograms += drainedFluidPerArea * cellAreaSquareMeters;
            for (std::size_t speciesIndex = 0U; speciesIndex < maximumReactiveSoluteSpeciesCount; ++speciesIndex) {
                chunkFlux.seepageOutflowSoluteMassKilograms[speciesIndex] +=
                    drainedSolutePerArea[speciesIndex] * cellAreaSquareMeters;
            }
        }
        chunkMutatedFlags[chunkIndex] = chunkMutated ? 1U : 0U;
    });
}

} // namespace derivean::engine::stratifiedContinuum::detail
