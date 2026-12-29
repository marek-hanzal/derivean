#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/EvaluateSolidMixtureProperties.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalSupportPropagationHelpers.hpp"
#include "stratified-continuum/fn/InternalUnsupportedSpanStress.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace derivean::engine::stratifiedContinuum {

std::vector<StratifiedSpanStressSummary> evaluateStratifiedStressField(
    StratifiedMatterVolume& volume, const StratifiedContinuumMaterialCatalog& catalog,
    const StratifiedEvolutionParameters& parameters) {
    const std::size_t columnCount =
        static_cast<std::size_t>(volume.columnCountEast) * static_cast<std::size_t>(volume.columnCountNorth);
    const std::size_t spanCount = volume.spans.size();
    std::vector<StratifiedSpanStressSummary> summaries(spanCount);
    if (columnCount == 0U || spanCount == 0U) {
        return summaries;
    }

    auto& workspace = detail::acquireStratifiedContinuumStepWorkspace();
    const double gravity = catalog.surfaceGravityMetersPerSecondSquared;
    const std::size_t chunkCount = detail::computeFluxReductionChunkCount(columnCount);
    workspace.directOverburdenPascals.assign(spanCount, 0.0);
    workspace.unsupportedStackBottomMeters.assign(spanCount, 0.0);
    workspace.unsupportedStackTopMeters.assign(spanCount, 0.0);
    workspace.unsupportedStackTotalMassPerArea.assign(spanCount, 0.0);
    workspace.chunkUnsupportedSpanCounts.assign(chunkCount, 0U);

    detail::runDeterministicIndexBatch(chunkCount, parameters.workQueue, [&](std::size_t chunkIndex) {
        const std::size_t beginColumn = chunkIndex * detail::deterministicFluxReductionChunkColumns;
        const std::size_t endColumn =
            std::min(columnCount, beginColumn + detail::deterministicFluxReductionChunkColumns);
        std::uint64_t chunkUnsupportedCount = 0U;

        for (std::size_t columnIndex = beginColumn; columnIndex < endColumn; ++columnIndex) {
            const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
            const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
            for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
                const StratifiedColumnSpan& span = volume.spans[spanIndex];
                const bool touchesBelow = spanIndex > beginOffset && (span.bottomElevationMeters <=
                                                                      volume.spans[spanIndex - 1U].topElevationMeters +
                                                                          verticalContactToleranceMeters);
                const bool restsOnBase =
                    spanIndex == beginOffset &&
                    (span.bottomElevationMeters <= volume.basalElevationMeters + verticalContactToleranceMeters);
                const bool directlyGrounded =
                    restsOnBase || (touchesBelow && summaries[spanIndex - 1U].isDirectlyGrounded);
                summaries[spanIndex].isDirectlyGrounded = directlyGrounded;
                summaries[spanIndex].hasExposedAirGapBelow = (!restsOnBase && !touchesBelow);
                if (!directlyGrounded) {
                    ++chunkUnsupportedCount;
                }

                double exposedSides = 0.0;
                const double thicknessMeters =
                    std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
                detail::forEachValidCardinalNeighborColumn(
                    columnIndex, volume,
                    [&](std::int64_t deltaEast, std::int64_t deltaNorth, std::size_t /*neighborColumnIndex*/) {
                        double coveredHeight = 0.0;
                        detail::forEachOverlappingNeighborSpan(
                            columnIndex, span, volume, deltaEast, deltaNorth,
                            [&](std::size_t /*neighborIndex*/, double overlapHeight) {
                                coveredHeight += overlapHeight;
                            });
                        exposedSides += std::clamp((thicknessMeters - coveredHeight) / thicknessMeters, 0.0, 1.0);
                    });
                summaries[spanIndex].exposedLateralFaceFraction = exposedSides * 0.25;
            }

            double accumulatedAbovePascals = 0.0;
            for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
                const std::size_t spanIndex = endOffset - 1U - reverseStep;
                const StratifiedColumnSpan& span = volume.spans[spanIndex];
                const double selfWeightPascals =
                    detail::computeSpanTotalArealMassKilogramsPerSquareMeter(span) * gravity;
                workspace.directOverburdenPascals[spanIndex] = accumulatedAbovePascals + 0.5 * selfWeightPascals;
                const bool touchesBelow = spanIndex > beginOffset && (span.bottomElevationMeters <=
                                                                      volume.spans[spanIndex - 1U].topElevationMeters +
                                                                          verticalContactToleranceMeters);
                accumulatedAbovePascals = touchesBelow ? (accumulatedAbovePascals + selfWeightPascals) : 0.0;
            }

            std::size_t cursor = beginOffset;
            while (cursor < endOffset) {
                if (summaries[cursor].isDirectlyGrounded) {
                    ++cursor;
                    continue;
                }
                std::size_t groupEnd = cursor + 1U;
                double groupMass = detail::computeSpanTotalArealMassKilogramsPerSquareMeter(volume.spans[cursor]);
                while (groupEnd < endOffset && !summaries[groupEnd].isDirectlyGrounded &&
                       volume.spans[groupEnd].bottomElevationMeters <=
                           volume.spans[groupEnd - 1U].topElevationMeters + verticalContactToleranceMeters) {
                    groupMass += detail::computeSpanTotalArealMassKilogramsPerSquareMeter(volume.spans[groupEnd]);
                    ++groupEnd;
                }
                const double bottomElevationMeters = volume.spans[cursor].bottomElevationMeters;
                const double topElevationMeters = volume.spans[groupEnd - 1U].topElevationMeters;
                for (std::size_t spanIndex = cursor; spanIndex < groupEnd; ++spanIndex) {
                    workspace.unsupportedStackBottomMeters[spanIndex] = bottomElevationMeters;
                    workspace.unsupportedStackTopMeters[spanIndex] = topElevationMeters;
                    workspace.unsupportedStackTotalMassPerArea[spanIndex] = groupMass;
                }
                cursor = groupEnd;
            }
        }
        workspace.chunkUnsupportedSpanCounts[chunkIndex] = chunkUnsupportedCount;
    });

    std::uint64_t totalUnsupportedSpanCount = 0U;
    for (const std::uint64_t chunkUnsupported : workspace.chunkUnsupportedSpanCounts) {
        totalUnsupportedSpanCount += chunkUnsupported;
    }

    const bool hasUnsupportedSpans = totalUnsupportedSpanCount > 0U;
    if (hasUnsupportedSpans) {
        detail::propagateDirectionalSupportMetrics(volume, parameters.workQueue, summaries, workspace);
        detail::propagateArchingLoadToGroundedPillars(volume, summaries, gravity, parameters.workQueue, workspace);
    }

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        double accumulatedPillarTransferPascals = 0.0;

        for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
            const std::size_t spanIndex = endOffset - 1U - reverseStep;
            StratifiedColumnSpan& span = volume.spans[spanIndex];
            StratifiedSpanStressSummary& summary = summaries[spanIndex];
            const SolidMatrixPropertyRow solidRow = evaluateEffectiveSolidMatrixRow(span, catalog);
            const double effectiveTensile =
                computeEffectiveTensileStrengthMegapascals(solidRow, static_cast<double>(span.cementationFraction),
                                                           static_cast<double>(span.brittleDamageFraction));
            summary.effectiveTensileStrengthMegapascals = effectiveTensile;
            summary.effectiveShearStrengthMegapascals =
                std::max(0.1, solidRow.shearToTensileStrengthRatio) * effectiveTensile;

            if (summary.isDirectlyGrounded) {
                if (!hasUnsupportedSpans) {
                    summary.distanceToGroundedEastNegativeMeters = 0.0;
                    summary.distanceToGroundedEastPositiveMeters = 0.0;
                    summary.distanceToGroundedNorthNegativeMeters = 0.0;
                    summary.distanceToGroundedNorthPositiveMeters = 0.0;
                } else {
                    accumulatedPillarTransferPascals += workspace.pillarTransferredLoadPascals[spanIndex];
                }
                const double selfWeightPascals =
                    detail::computeSpanTotalArealMassKilogramsPerSquareMeter(span) * gravity;
                summary.compressiveStressMegapascals =
                    (workspace.directOverburdenPascals[spanIndex] + accumulatedPillarTransferPascals) /
                    pascalsPerMegapascal;
                summary.basalCompressiveStressMegapascals =
                    (workspace.directOverburdenPascals[spanIndex] + 0.5 * selfWeightPascals +
                     accumulatedPillarTransferPascals) /
                    pascalsPerMegapascal;
            } else {
                accumulatedPillarTransferPascals = 0.0;
                detail::evaluateUnsupportedSpanStressSummary(spanIndex, span, volume, parameters, workspace, gravity,
                                                             summary);
            }

            span.compressiveStressMegapascals = static_cast<float>(summary.compressiveStressMegapascals);
            span.tensileStressMegapascals = static_cast<float>(summary.flexuralTensileDemandMegapascals);
            span.effectiveTensileStrengthMegapascals = static_cast<float>(summary.effectiveTensileStrengthMegapascals);
        }
    });

    return summaries;
}

} // namespace derivean::engine::stratifiedContinuum
