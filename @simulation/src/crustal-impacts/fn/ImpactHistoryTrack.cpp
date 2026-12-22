#include "crustal-impacts/fn/MaterialCoordinateMapping.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

// Appends a monotonic arrival-fluence cohort knot (fluence, cumulativeBurialDepthMeters, cumulativeOpticalDepth) to a
// cell's compact fixed-capacity history track. Losslessly merges collinear points and compacts the lowest-error older
// interior knot when full, always preserving the generation birth knot (0) and the newest step endpoints (K1).
void appendCellImpactHistoryKnot(CellImpactHistoryTrack& track, double fluencePerSquareKilometer,
                                 double cumulativeBurialDepthMeters,
                                 double cumulativeDegradationOpticalDepth) noexcept {
    const float clampedFluence = static_cast<float>(std::max(fluencePerSquareKilometer, 0.0));
    const float clampedBurial = static_cast<float>(std::max(cumulativeBurialDepthMeters, 0.0));
    const float clampedOpticalDepth = static_cast<float>(std::max(cumulativeDegradationOpticalDepth, 0.0));
    const CellImpactHistoryKnot candidate{
        .fluencePerSquareKilometer = clampedFluence,
        .cumulativeBurialDepthMeters = clampedBurial,
        .cumulativeDegradationOpticalDepth = clampedOpticalDepth,
    };

    if (track.knotCount == 0U) {
        track.knots[0U] = candidate;
        track.knotCount = 1U;
        return;
    }

    const CellImpactHistoryKnot& last = track.knots[track.knotCount - 1U];
    const CellImpactHistoryKnot monotonicCandidate{
        .fluencePerSquareKilometer = std::max(candidate.fluencePerSquareKilometer, last.fluencePerSquareKilometer),
        .cumulativeBurialDepthMeters =
            std::max(candidate.cumulativeBurialDepthMeters, last.cumulativeBurialDepthMeters),
        .cumulativeDegradationOpticalDepth =
            std::max(candidate.cumulativeDegradationOpticalDepth, last.cumulativeDegradationOpticalDepth),
    };
    if (monotonicCandidate == last) {
        return;
    }

    if (track.knotCount >= 2U) {
        const CellImpactHistoryKnot& previous = track.knots[track.knotCount - 2U];
        const double spanFluence = static_cast<double>(monotonicCandidate.fluencePerSquareKilometer) -
                                   static_cast<double>(previous.fluencePerSquareKilometer);
        if (spanFluence <= 0.0) {
            // Two consecutive zero-fluence pulses at identical arrival fluence collapse losslessly to the latest jump.
            track.knots[track.knotCount - 1U] = monotonicCandidate;
            return;
        }
        const double middleOffset = static_cast<double>(last.fluencePerSquareKilometer) -
                                    static_cast<double>(previous.fluencePerSquareKilometer);
        if (middleOffset > 0.0 && static_cast<double>(monotonicCandidate.fluencePerSquareKilometer) >
                                      static_cast<double>(last.fluencePerSquareKilometer)) {
            const double fraction = middleOffset / spanFluence;
            const double expectedBurial =
                static_cast<double>(previous.cumulativeBurialDepthMeters) +
                fraction * (static_cast<double>(monotonicCandidate.cumulativeBurialDepthMeters) -
                            static_cast<double>(previous.cumulativeBurialDepthMeters));
            const double expectedOpticalDepth =
                static_cast<double>(previous.cumulativeDegradationOpticalDepth) +
                fraction * (static_cast<double>(monotonicCandidate.cumulativeDegradationOpticalDepth) -
                            static_cast<double>(previous.cumulativeDegradationOpticalDepth));
            const double burialTolerance =
                1.0e-4 * std::max(1.0, static_cast<double>(monotonicCandidate.cumulativeBurialDepthMeters));
            const double opticalTolerance =
                1.0e-4 * std::max(1.0, static_cast<double>(monotonicCandidate.cumulativeDegradationOpticalDepth));
            if (std::abs(static_cast<double>(last.cumulativeBurialDepthMeters) - expectedBurial) <= burialTolerance &&
                std::abs(static_cast<double>(last.cumulativeDegradationOpticalDepth) - expectedOpticalDepth) <=
                    opticalTolerance) {
                track.knots[track.knotCount - 1U] = monotonicCandidate;
                return;
            }
        }
    }

    if (track.knotCount < maximumCellImpactHistoryKnotCount) {
        track.knots[track.knotCount++] = monotonicCandidate;
        return;
    }

    // Compact the lowest-error interior knot in [1, knotCount - 2], strictly preserving knot 0 (generation birth) and
    // knot (knotCount - 1) (newest pre-step state so fresh arriving craters always stay exact).
    const double totalFluenceScale =
        std::max(static_cast<double>(monotonicCandidate.fluencePerSquareKilometer), 1.0e-12);
    const double totalBurialScale = std::max(static_cast<double>(monotonicCandidate.cumulativeBurialDepthMeters), 1.0);
    const double totalOpticalScale =
        std::max(static_cast<double>(monotonicCandidate.cumulativeDegradationOpticalDepth), 1.0);
    std::uint8_t bestDropIndex = 1U;
    double minimumError = 1.0e30;
    for (std::uint8_t interiorIndex = 1U; interiorIndex + 1U < track.knotCount; ++interiorIndex) {
        const auto& leftKnot = track.knots[interiorIndex - 1U];
        const auto& middleKnot = track.knots[interiorIndex];
        const auto& rightKnot = track.knots[interiorIndex + 1U];
        const double chordFluenceSpan = static_cast<double>(rightKnot.fluencePerSquareKilometer) -
                                        static_cast<double>(leftKnot.fluencePerSquareKilometer);
        double errorScore = 0.0;
        if (chordFluenceSpan > 0.0) {
            const double fraction = std::clamp((static_cast<double>(middleKnot.fluencePerSquareKilometer) -
                                                static_cast<double>(leftKnot.fluencePerSquareKilometer)) /
                                                   chordFluenceSpan,
                                               0.0, 1.0);
            const double interpolatedBurial = static_cast<double>(leftKnot.cumulativeBurialDepthMeters) +
                                              fraction * (static_cast<double>(rightKnot.cumulativeBurialDepthMeters) -
                                                          static_cast<double>(leftKnot.cumulativeBurialDepthMeters));
            const double interpolatedOptical =
                static_cast<double>(leftKnot.cumulativeDegradationOpticalDepth) +
                fraction * (static_cast<double>(rightKnot.cumulativeDegradationOpticalDepth) -
                            static_cast<double>(leftKnot.cumulativeDegradationOpticalDepth));
            const double normalizedDeviation =
                std::abs(static_cast<double>(middleKnot.cumulativeBurialDepthMeters) - interpolatedBurial) /
                    totalBurialScale +
                std::abs(static_cast<double>(middleKnot.cumulativeDegradationOpticalDepth) - interpolatedOptical) /
                    totalOpticalScale;
            const double recencyWeight = 1.0 + 0.25 * static_cast<double>(interiorIndex);
            errorScore = normalizedDeviation * (chordFluenceSpan / totalFluenceScale) * recencyWeight;
        }
        if (errorScore < minimumError) {
            minimumError = errorScore;
            bestDropIndex = interiorIndex;
        }
    }
    for (std::uint8_t shiftIndex = bestDropIndex; shiftIndex + 1U < track.knotCount; ++shiftIndex) {
        track.knots[shiftIndex] = track.knots[shiftIndex + 1U];
    }
    track.knots[track.knotCount - 1U] = monotonicCandidate;
}

// Evaluates exact post-arrival burial depth [m] and unclamped degradation optical depth accumulated strictly AFTER
// arrivalFluence on a monotonic cohort track (right-continuous at zero-fluence jumps, zero division by zero).
void evaluateCellImpactHistoryTrackAtArrival(const CellImpactHistoryTrack& track, double arrivalFluence,
                                             double& postArrivalBurialMetersOut,
                                             double& postArrivalOpticalDepthOut) noexcept {
    postArrivalBurialMetersOut = 0.0;
    postArrivalOpticalDepthOut = 0.0;
    if (track.knotCount == 0U) {
        return;
    }
    const auto& finalKnot = track.knots[track.knotCount - 1U];
    const double finalBurial = static_cast<double>(finalKnot.cumulativeBurialDepthMeters);
    const double finalOpticalDepth = static_cast<double>(finalKnot.cumulativeDegradationOpticalDepth);
    if (track.knotCount == 1U || arrivalFluence <= static_cast<double>(track.knots[0U].fluencePerSquareKilometer)) {
        const double initialBurial = static_cast<double>(track.knots[0U].cumulativeBurialDepthMeters);
        const double initialOpticalDepth = static_cast<double>(track.knots[0U].cumulativeDegradationOpticalDepth);
        if (arrivalFluence < static_cast<double>(track.knots[0U].fluencePerSquareKilometer)) {
            postArrivalBurialMetersOut = std::min(finalBurial, maximumCumulativeBurialDepthMeters);
            postArrivalOpticalDepthOut = finalOpticalDepth;
        } else {
            postArrivalBurialMetersOut =
                std::min(std::max(0.0, finalBurial - initialBurial), maximumCumulativeBurialDepthMeters);
            postArrivalOpticalDepthOut = std::max(0.0, finalOpticalDepth - initialOpticalDepth);
        }
        return;
    }
    if (arrivalFluence >= static_cast<double>(finalKnot.fluencePerSquareKilometer)) {
        postArrivalBurialMetersOut = 0.0;
        postArrivalOpticalDepthOut = 0.0;
        return;
    }

    // Locate the LAST knot index whose fluence <= arrivalFluence; guarantees knots[segment + 1].fluence >
    // arrivalFluence.
    std::uint8_t segmentIndex = 0U;
    for (std::uint8_t index = 1U; index < track.knotCount; ++index) {
        if (static_cast<double>(track.knots[index].fluencePerSquareKilometer) <= arrivalFluence) {
            segmentIndex = index;
        } else {
            break;
        }
    }
    if (segmentIndex + 1U >= track.knotCount) {
        postArrivalBurialMetersOut = 0.0;
        postArrivalOpticalDepthOut = 0.0;
        return;
    }
    const auto& leftKnot = track.knots[segmentIndex];
    const auto& rightKnot = track.knots[segmentIndex + 1U];
    const double leftFluence = static_cast<double>(leftKnot.fluencePerSquareKilometer);
    const double rightFluence = static_cast<double>(rightKnot.fluencePerSquareKilometer);
    const double fraction = rightFluence > leftFluence
                                ? std::clamp((arrivalFluence - leftFluence) / (rightFluence - leftFluence), 0.0, 1.0)
                                : 1.0;
    const double burialAtArrival = static_cast<double>(leftKnot.cumulativeBurialDepthMeters) +
                                   fraction * (static_cast<double>(rightKnot.cumulativeBurialDepthMeters) -
                                               static_cast<double>(leftKnot.cumulativeBurialDepthMeters));
    const double opticalAtArrival = static_cast<double>(leftKnot.cumulativeDegradationOpticalDepth) +
                                    fraction * (static_cast<double>(rightKnot.cumulativeDegradationOpticalDepth) -
                                                static_cast<double>(leftKnot.cumulativeDegradationOpticalDepth));
    postArrivalBurialMetersOut =
        std::min(std::max(0.0, finalBurial - burialAtArrival), maximumCumulativeBurialDepthMeters);
    postArrivalOpticalDepthOut = std::max(0.0, finalOpticalDepth - opticalAtArrival);
}

} // namespace derivean::simulation::crustalImpacts
