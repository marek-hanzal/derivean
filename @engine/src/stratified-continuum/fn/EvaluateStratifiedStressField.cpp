#include "stratified-continuum/fn/EvaluateStratifiedStressField.hpp"

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/fn/EvaluatePoreContinuumLaws.hpp"
#include "stratified-continuum/fn/InternalStratifiedColumnHelpers.hpp"
#include "stratified-continuum/fn/InternalSupportPropagationHelpers.hpp"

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

    const double gravity = catalog.surfaceGravityMetersPerSecondSquared;
    std::vector<double> directOverburdenPascals(spanCount, 0.0);
    std::vector<double> unsupportedStackBottomMeters(spanCount, 0.0);
    std::vector<double> unsupportedStackTopMeters(spanCount, 0.0);
    std::vector<double> unsupportedStackTotalMassPerArea(spanCount, 0.0);

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        for (std::size_t spanIndex = beginOffset; spanIndex < endOffset; ++spanIndex) {
            const StratifiedColumnSpan& span = volume.spans[spanIndex];
            const bool touchesBelow = spanIndex > beginOffset &&
                                      (span.bottomElevationMeters <= volume.spans[spanIndex - 1U].topElevationMeters +
                                                                         verticalContactToleranceMeters);
            const bool restsOnBase =
                spanIndex == beginOffset &&
                (span.bottomElevationMeters <= volume.basalElevationMeters + verticalContactToleranceMeters);
            summaries[spanIndex].isDirectlyGrounded =
                restsOnBase || (touchesBelow && summaries[spanIndex - 1U].isDirectlyGrounded);
            summaries[spanIndex].hasExposedAirGapBelow = (!restsOnBase && !touchesBelow);

            double exposedSides = 0.0;
            const double thicknessMeters =
                std::max(span.topElevationMeters - span.bottomElevationMeters, minimumSpanThicknessMeters);
            for (const auto& [deltaEast, deltaNorth] : detail::cardinalNeighborOffsets) {
                double coveredHeight = 0.0;
                detail::forEachOverlappingNeighborSpan(columnIndex, span, volume, deltaEast, deltaNorth,
                                                       [&](std::size_t /*neighborIndex*/, double overlapHeight) {
                                                           coveredHeight += overlapHeight;
                                                       });
                exposedSides += std::clamp((thicknessMeters - coveredHeight) / thicknessMeters, 0.0, 1.0);
            }
            summaries[spanIndex].exposedLateralFaceFraction = exposedSides * 0.25;
        }

        double accumulatedAbovePascals = 0.0;
        for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
            const std::size_t spanIndex = endOffset - 1U - reverseStep;
            const StratifiedColumnSpan& span = volume.spans[spanIndex];
            const double selfWeightPascals = detail::computeSpanTotalArealMassKilogramsPerSquareMeter(span) * gravity;
            directOverburdenPascals[spanIndex] = accumulatedAbovePascals + 0.5 * selfWeightPascals;
            const bool touchesBelow = spanIndex > beginOffset &&
                                      (span.bottomElevationMeters <= volume.spans[spanIndex - 1U].topElevationMeters +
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
                unsupportedStackBottomMeters[spanIndex] = bottomElevationMeters;
                unsupportedStackTopMeters[spanIndex] = topElevationMeters;
                unsupportedStackTotalMassPerArea[spanIndex] = groupMass;
            }
            cursor = groupEnd;
        }
    });

    std::vector<double> minimumSoffitEastMeters;
    std::vector<double> minimumSoffitNorthMeters;
    std::vector<double> cantileverLengthMeters;
    detail::propagateDirectionalSupportMetrics(volume, parameters.workQueue, summaries, minimumSoffitEastMeters,
                                               minimumSoffitNorthMeters, cantileverLengthMeters);
    const std::vector<double> pillarTransferredLoadPascals =
        detail::propagateArchingLoadToGroundedPillars(volume, summaries, gravity, parameters.workQueue);

    detail::runDeterministicIndexBatch(columnCount, parameters.workQueue, [&](std::size_t columnIndex) {
        const std::size_t beginOffset = volume.columnSpanOffsets[columnIndex];
        const std::size_t endOffset = volume.columnSpanOffsets[columnIndex + 1U];
        double accumulatedPillarTransferPascals = 0.0;

        for (std::size_t reverseStep = 0U; reverseStep < (endOffset - beginOffset); ++reverseStep) {
            const std::size_t spanIndex = endOffset - 1U - reverseStep;
            StratifiedColumnSpan& span = volume.spans[spanIndex];
            StratifiedSpanStressSummary& summary = summaries[spanIndex];
            const SolidMatrixPropertyRow& solidRow = resolveSolidMaterialRow(catalog, span.materialPropertyRowIndex);
            const double effectiveTensile = computeEffectiveTensileStrengthMegapascals(
                solidRow, span.cementationFraction, span.brittleDamageFraction);
            summary.effectiveTensileStrengthMegapascals = effectiveTensile;
            summary.effectiveShearStrengthMegapascals =
                std::max(0.1, solidRow.shearToTensileStrengthRatio) * effectiveTensile;

            if (summary.isDirectlyGrounded) {
                accumulatedPillarTransferPascals += pillarTransferredLoadPascals[spanIndex];
                summary.compressiveStressMegapascals =
                    (directOverburdenPascals[spanIndex] + accumulatedPillarTransferPascals) / pascalsPerMegapascal;
                summary.flexuralTensileDemandMegapascals = 0.0;
                summary.shearStressDemandMegapascals = 0.0;
                summary.exceedsStructuralCapacity = false;
            } else {
                accumulatedPillarTransferPascals = 0.0;
                const double stackThicknessMeters =
                    std::max(unsupportedStackTopMeters[spanIndex] - unsupportedStackBottomMeters[spanIndex],
                             minimumSpanThicknessMeters);
                const double stackBulkDensity = unsupportedStackTotalMassPerArea[spanIndex] / stackThicknessMeters;

                const bool twoSidedEast = std::isfinite(summary.distanceToGroundedEastNegativeMeters) &&
                                          std::isfinite(summary.distanceToGroundedEastPositiveMeters);
                const bool twoSidedNorth = std::isfinite(summary.distanceToGroundedNorthNegativeMeters) &&
                                           std::isfinite(summary.distanceToGroundedNorthPositiveMeters);
                summary.isSupportedTwoSidedEast = twoSidedEast;
                summary.isSupportedTwoSidedNorth = twoSidedNorth;

                const double clearSpanEast = twoSidedEast ? std::max(volume.columnSpacingMeters,
                                                                     summary.distanceToGroundedEastNegativeMeters +
                                                                         summary.distanceToGroundedEastPositiveMeters -
                                                                         volume.columnSpacingMeters)
                                                          : std::numeric_limits<double>::infinity();
                const double clearSpanNorth =
                    twoSidedNorth
                        ? std::max(volume.columnSpacingMeters, summary.distanceToGroundedNorthNegativeMeters +
                                                                   summary.distanceToGroundedNorthPositiveMeters -
                                                                   volume.columnSpacingMeters)
                        : std::numeric_limits<double>::infinity();
                summary.bridgeClearSpanLengthMeters = std::min(clearSpanEast, clearSpanNorth);
                summary.cantileverOverhangLengthMeters = cantileverLengthMeters[spanIndex];

                if (twoSidedEast || twoSidedNorth) {
                    const bool eastControls = clearSpanEast <= clearSpanNorth;
                    const double clearSpanMeters = eastControls ? clearSpanEast : clearSpanNorth;
                    const double minimumSoffitMeters =
                        eastControls ? minimumSoffitEastMeters[spanIndex] : minimumSoffitNorthMeters[spanIndex];
                    const double camberRiseMeters =
                        std::isfinite(minimumSoffitMeters)
                            ? std::max(0.0, span.bottomElevationMeters - minimumSoffitMeters)
                            : 0.0;
                    summary.archSoffitCamberRiseMeters = camberRiseMeters;

                    const double distanceNegativeMeters = eastControls ? summary.distanceToGroundedEastNegativeMeters
                                                                       : summary.distanceToGroundedNorthNegativeMeters;
                    const double distancePositiveMeters = eastControls ? summary.distanceToGroundedEastPositiveMeters
                                                                       : summary.distanceToGroundedNorthPositiveMeters;
                    const double normalizedOffsetFromMidspan =
                        std::clamp(std::abs(distanceNegativeMeters - distancePositiveMeters) /
                                       std::max(clearSpanMeters, volume.columnSpacingMeters),
                                   0.0, 1.0);
                    const double spanMidpointMeters = 0.5 * (span.bottomElevationMeters + span.topElevationMeters);
                    const double relativeHeightInRoof = std::clamp(
                        (spanMidpointMeters - unsupportedStackBottomMeters[spanIndex]) / stackThicknessMeters, 0.0,
                        1.0);

                    const double thrustLineRelativeHeight =
                        0.15 + 0.75 * (1.0 - normalizedOffsetFromMidspan * normalizedOffsetFromMidspan);
                    const double distanceBelowThrustLine =
                        std::max(0.0, thrustLineRelativeHeight - relativeHeightInRoof);
                    const double archCoreWeight =
                        std::exp(-(distanceBelowThrustLine * distanceBelowThrustLine) / 0.045);

                    const double effectiveInternalRiseMeters =
                        std::max(camberRiseMeters + 0.35 * stackThicknessMeters, 0.25 * stackThicknessMeters);
                    const double compressiveRibFraction =
                        std::clamp(1.5 / std::max(stackThicknessMeters, minimumSpanThicknessMeters), 0.30, 1.0);
                    const double meanArchThrustMegapascals =
                        (stackBulkDensity * gravity * clearSpanMeters * clearSpanMeters) /
                        (8.0 * effectiveInternalRiseMeters * compressiveRibFraction * pascalsPerMegapascal);

                    // Free-soffit boundary condition (sigma_zz = 0 at open ceiling): overburden above the parabolic
                    // thrust line arches laterally into grounded pillars, leaving the hanging belly unloaded while
                    // concentrating compressive thrust along the arch rib (Bruthans et al. 2014, Fig. 2).
                    summary.archCompressiveThrustMegapascals = meanArchThrustMegapascals * archCoreWeight;
                    summary.compressiveStressMegapascals =
                        archCoreWeight * (directOverburdenPascals[spanIndex] / pascalsPerMegapascal) +
                        summary.archCompressiveThrustMegapascals;

                    const double rawFlexuralMegapascals = (clampedBridgeFlexuralStressCoefficient * stackBulkDensity *
                                                           gravity * clearSpanMeters * clearSpanMeters) /
                                                          (stackThicknessMeters * pascalsPerMegapascal);
                    const double camberReliefGate =
                        parameters.enableArchThrustRelief
                            ? std::clamp(camberRiseMeters / std::max(0.25 * stackThicknessMeters, 0.25), 0.0, 1.0)
                            : 0.0;
                    const double reliefMegapascals =
                        camberReliefGate *
                        std::min(maximumArchThrustReliefFraction * rawFlexuralMegapascals, meanArchThrustMegapascals);
                    summary.flexuralTensileDemandMegapascals =
                        std::max(0.0, rawFlexuralMegapascals - reliefMegapascals);
                    summary.shearStressDemandMegapascals =
                        (0.5 * rectangularBeamShearFactor * stackBulkDensity * gravity * clearSpanMeters) /
                        pascalsPerMegapascal;
                } else if (summary.cantileverOverhangLengthMeters > 0.0) {
                    const double overhangLength = summary.cantileverOverhangLengthMeters;
                    summary.compressiveStressMegapascals =
                        (directOverburdenPascals[spanIndex] / pascalsPerMegapascal) * 0.20;
                    summary.flexuralTensileDemandMegapascals = (cantileverFlexuralStressCoefficient * stackBulkDensity *
                                                                gravity * overhangLength * overhangLength) /
                                                               (stackThicknessMeters * pascalsPerMegapascal);
                    summary.shearStressDemandMegapascals =
                        (rectangularBeamShearFactor * stackBulkDensity * gravity * overhangLength) /
                        pascalsPerMegapascal;
                } else {
                    summary.compressiveStressMegapascals = 0.0;
                    summary.flexuralTensileDemandMegapascals = std::numeric_limits<double>::infinity();
                    summary.shearStressDemandMegapascals = std::numeric_limits<double>::infinity();
                }

                summary.exceedsStructuralCapacity =
                    (summary.flexuralTensileDemandMegapascals > summary.effectiveTensileStrengthMegapascals) ||
                    (summary.shearStressDemandMegapascals > summary.effectiveShearStrengthMegapascals);
            }

            span.compressiveStressMegapascals = summary.compressiveStressMegapascals;
            span.tensileStressMegapascals = summary.flexuralTensileDemandMegapascals;
            span.effectiveTensileStrengthMegapascals = summary.effectiveTensileStrengthMegapascals;
        }
    });

    return summaries;
}

} // namespace derivean::engine::stratifiedContinuum
