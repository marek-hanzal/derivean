#pragma once

#include "stratified-continuum/constant/StratifiedContinuumConstants.hpp"
#include "stratified-continuum/schema/StratifiedColumnSpan.hpp"
#include "stratified-continuum/schema/StratifiedContinuumStepWorkspace.hpp"
#include "stratified-continuum/schema/StratifiedEvolutionParameters.hpp"
#include "stratified-continuum/schema/StratifiedMatterVolume.hpp"
#include "stratified-continuum/schema/StratifiedSpanStressSummary.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>

namespace derivean::engine::stratifiedContinuum::detail {

inline void evaluateUnsupportedSpanStressSummary(std::size_t spanIndex, const StratifiedColumnSpan& span,
                                                 const StratifiedMatterVolume& volume,
                                                 const StratifiedEvolutionParameters& parameters,
                                                 const StratifiedContinuumStepWorkspace& workspace, double gravity,
                                                 StratifiedSpanStressSummary& summary) noexcept {
    const double stackThicknessMeters =
        std::max(workspace.unsupportedStackTopMeters[spanIndex] - workspace.unsupportedStackBottomMeters[spanIndex],
                 minimumSpanThicknessMeters);
    const double stackBulkDensity = workspace.unsupportedStackTotalMassPerArea[spanIndex] / stackThicknessMeters;

    const bool twoSidedEast = std::isfinite(summary.distanceToGroundedEastNegativeMeters) &&
                              std::isfinite(summary.distanceToGroundedEastPositiveMeters);
    const bool twoSidedNorth = std::isfinite(summary.distanceToGroundedNorthNegativeMeters) &&
                               std::isfinite(summary.distanceToGroundedNorthPositiveMeters);
    summary.isSupportedTwoSidedEast = twoSidedEast;
    summary.isSupportedTwoSidedNorth = twoSidedNorth;

    const double clearSpanEast =
        twoSidedEast ? std::max(volume.columnSpacingMeters, summary.distanceToGroundedEastNegativeMeters +
                                                                summary.distanceToGroundedEastPositiveMeters -
                                                                volume.columnSpacingMeters)
                     : std::numeric_limits<double>::infinity();
    const double clearSpanNorth =
        twoSidedNorth ? std::max(volume.columnSpacingMeters, summary.distanceToGroundedNorthNegativeMeters +
                                                                 summary.distanceToGroundedNorthPositiveMeters -
                                                                 volume.columnSpacingMeters)
                      : std::numeric_limits<double>::infinity();
    summary.bridgeClearSpanLengthMeters = std::min(clearSpanEast, clearSpanNorth);
    summary.cantileverOverhangLengthMeters = workspace.cantileverLengthMeters[spanIndex];

    if (twoSidedEast || twoSidedNorth) {
        const bool eastControls = clearSpanEast <= clearSpanNorth;
        const double clearSpanMeters = eastControls ? clearSpanEast : clearSpanNorth;
        const double minimumSoffitMeters =
            eastControls ? workspace.minimumSoffitEastMeters[spanIndex] : workspace.minimumSoffitNorthMeters[spanIndex];
        const double camberRiseMeters =
            std::isfinite(minimumSoffitMeters) ? std::max(0.0, span.bottomElevationMeters - minimumSoffitMeters) : 0.0;
        summary.archSoffitCamberRiseMeters = camberRiseMeters;

        const double distanceNegative =
            eastControls ? summary.distanceToGroundedEastNegativeMeters : summary.distanceToGroundedNorthNegativeMeters;
        const double distancePositive =
            eastControls ? summary.distanceToGroundedEastPositiveMeters : summary.distanceToGroundedNorthPositiveMeters;
        const double normalizedOffsetFromMidspan = std::clamp(std::abs(distanceNegative - distancePositive) /
                                                                  std::max(clearSpanMeters, volume.columnSpacingMeters),
                                                              0.0, 1.0);
        const double relativeHeightInRoof = std::clamp((0.5 * (span.bottomElevationMeters + span.topElevationMeters) -
                                                        workspace.unsupportedStackBottomMeters[spanIndex]) /
                                                           stackThicknessMeters,
                                                       0.0, 1.0);
        const double distanceBelowThrustLine =
            std::max(0.0, (0.15 + 0.75 * (1.0 - normalizedOffsetFromMidspan * normalizedOffsetFromMidspan)) -
                              relativeHeightInRoof);
        const double archCoreWeight = std::exp(-(distanceBelowThrustLine * distanceBelowThrustLine) / 0.045);
        const double effectiveRiseMeters =
            std::max(camberRiseMeters + 0.35 * stackThicknessMeters, 0.25 * stackThicknessMeters);
        const double compressiveRibFraction =
            std::clamp(1.5 / std::max(stackThicknessMeters, minimumSpanThicknessMeters), 0.30, 1.0);
        const double meanArchThrustMegapascals =
            (stackBulkDensity * gravity * clearSpanMeters * clearSpanMeters) /
            (8.0 * effectiveRiseMeters * compressiveRibFraction * pascalsPerMegapascal);

        summary.archCompressiveThrustMegapascals = meanArchThrustMegapascals * archCoreWeight;
        summary.compressiveStressMegapascals =
            archCoreWeight * (workspace.directOverburdenPascals[spanIndex] / pascalsPerMegapascal) +
            summary.archCompressiveThrustMegapascals;

        const double rawFlexuralMegapascals =
            (clampedBridgeFlexuralStressCoefficient * stackBulkDensity * gravity * clearSpanMeters * clearSpanMeters) /
            (stackThicknessMeters * pascalsPerMegapascal);
        const double camberReliefGate =
            parameters.enableArchThrustRelief
                ? std::clamp(camberRiseMeters / std::max(0.25 * stackThicknessMeters, 0.25), 0.0, 1.0)
                : 0.0;
        const double reliefMegapascals =
            camberReliefGate *
            std::min(maximumArchThrustReliefFraction * rawFlexuralMegapascals, meanArchThrustMegapascals);
        summary.flexuralTensileDemandMegapascals = std::max(0.0, rawFlexuralMegapascals - reliefMegapascals);
        summary.shearStressDemandMegapascals =
            (0.5 * rectangularBeamShearFactor * stackBulkDensity * gravity * clearSpanMeters) / pascalsPerMegapascal;
    } else if (summary.cantileverOverhangLengthMeters > 0.0) {
        const double overhangLength = summary.cantileverOverhangLengthMeters;
        summary.compressiveStressMegapascals =
            (workspace.directOverburdenPascals[spanIndex] / pascalsPerMegapascal) * 0.20;
        summary.flexuralTensileDemandMegapascals =
            (cantileverFlexuralStressCoefficient * stackBulkDensity * gravity * overhangLength * overhangLength) /
            (stackThicknessMeters * pascalsPerMegapascal);
        summary.shearStressDemandMegapascals =
            (rectangularBeamShearFactor * stackBulkDensity * gravity * overhangLength) / pascalsPerMegapascal;
    } else {
        summary.compressiveStressMegapascals = 0.0;
        summary.flexuralTensileDemandMegapascals = std::numeric_limits<double>::infinity();
        summary.shearStressDemandMegapascals = std::numeric_limits<double>::infinity();
    }

    summary.exceedsStructuralCapacity =
        (summary.flexuralTensileDemandMegapascals > summary.effectiveTensileStrengthMegapascals) ||
        (summary.shearStressDemandMegapascals > summary.effectiveShearStrengthMegapascals);
}

} // namespace derivean::engine::stratifiedContinuum::detail
