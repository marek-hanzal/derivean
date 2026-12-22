// Cohesive material-bound impact coordinate mapping & monotonic arrival-fluence cohort history header (987 lines):
// owns minimal SO(3) rotations, 1-ring surface generation enumeration, forward/inverse Lagrangian maps, per-band
// fluence & post-arrival burial/optical-depth cohort queries (K1), and baked relief sampling.
#pragma once

#include "crustal-impacts/constant/ImpactScalingConstants.hpp"
#include "crustal-impacts/schema/ImpactCraterCatalog.hpp"
#include "vector/fn/Vector3DoubleOperations.hpp"
#include "voronoi-sphere/location/fn/LocateDelaunayCell.hpp"
#include "voronoi-sphere/schema/VoronoiSphereGrid.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace derivean::simulation::crustalImpacts {

[[nodiscard]] inline core::Vector3Double readCellMaterialOriginDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t cellIndex) noexcept {
    const core::Vector3Double& worldDirection = surfaceGrid.cellDirections[cellIndex];
    if (cellIndex < catalog.cellMaterialOriginX.size() && cellIndex < catalog.cellMaterialOriginY.size() &&
        cellIndex < catalog.cellMaterialOriginZ.size()) {
        // Preserve exact 53-bit double worldDirection for motionless cells so remote plate drift never introduces
        // float32 quantization shifts onto stationary surfaces.
        if (catalog.cellMaterialOriginX[cellIndex] == static_cast<float>(worldDirection.coordinateX) &&
            catalog.cellMaterialOriginY[cellIndex] == static_cast<float>(worldDirection.coordinateY) &&
            catalog.cellMaterialOriginZ[cellIndex] == static_cast<float>(worldDirection.coordinateZ)) {
            return worldDirection;
        }
        const core::Vector3Double origin{
            static_cast<double>(catalog.cellMaterialOriginX[cellIndex]),
            static_cast<double>(catalog.cellMaterialOriginY[cellIndex]),
            static_cast<double>(catalog.cellMaterialOriginZ[cellIndex]),
        };
        const double lengthSquared = core::computeDotProduct(origin, origin);
        if (lengthSquared > 1.0e-12) {
            return core::scaleVector(origin, 1.0 / std::sqrt(lengthSquared));
        }
    }
    return worldDirection;
}

[[nodiscard]] inline std::uint32_t readCellSurfaceGenerationId(const ImpactCraterCatalog& catalog,
                                                               std::uint32_t cellIndex) noexcept {
    return cellIndex < catalog.cellSurfaceGenerationId.size() ? catalog.cellSurfaceGenerationId[cellIndex] : 0U;
}

// Returns true when per-band mesoscale fluence and history arrays are present and synchronized with the cell's scalar
// cellImpactFluencePerSquareKilometer (detects external manual scalar overrides in tests so fallback stays exact).
[[nodiscard]] inline bool hasCellSynchronizedMesoscaleBandData(const ImpactCraterCatalog& catalog,
                                                               std::uint32_t cellIndex) noexcept {
    return cellIndex < catalog.cellImpactFluencePerSquareKilometer.size() &&
           cellIndex < catalog.cellMesoscaleBandFluencePerSquareKilometer.size() &&
           cellIndex < catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer.size() &&
           catalog.cellImpactFluencePerSquareKilometer[cellIndex] ==
               catalog.cellMesoscaleBandReferenceFluencePerSquareKilometer[cellIndex];
}

// Reads the authoritative transmitted fluence [N(>=1 km)/km^2 equivalent] for a single mesoscale diameter band
// (falling back cleanly to scalar cellImpactFluencePerSquareKilometer on legacy or manually overridden catalogs).
[[nodiscard]] inline double readCellMesoscaleBandFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                         std::uint32_t bandIndex) noexcept {
    if (bandIndex < mesoscaleBandCount && hasCellSynchronizedMesoscaleBandData(catalog, cellIndex)) {
        return std::max(static_cast<double>(catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex]),
                        0.0);
    }
    return cellIndex < catalog.cellImpactFluencePerSquareKilometer.size()
               ? std::max(static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]), 0.0)
               : 0.0;
}

// Returns the maximum active fluence across the scalar reference channel and all 5 mesoscale bands at cellIndex.
[[nodiscard]] inline double readCellMaximumActiveFluence(const ImpactCraterCatalog& catalog,
                                                         std::uint32_t cellIndex) noexcept {
    double maximumFluence =
        cellIndex < catalog.cellImpactFluencePerSquareKilometer.size()
            ? std::max(static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]), 0.0)
            : 0.0;
    if (hasCellSynchronizedMesoscaleBandData(catalog, cellIndex)) {
        for (std::uint32_t bandIndex = 0U; bandIndex < mesoscaleBandCount; ++bandIndex) {
            maximumFluence = std::max(
                maximumFluence,
                std::max(static_cast<double>(catalog.cellMesoscaleBandFluencePerSquareKilometer[cellIndex][bandIndex]),
                         0.0));
        }
    }
    return maximumFluence;
}

// Appends a monotonic arrival-fluence cohort knot (fluence, cumulativeBurialDepthMeters, cumulativeOpticalDepth) to a
// cell's compact fixed-capacity history track. Losslessly merges collinear points and compacts the lowest-error older
// interior knot when full, always preserving the generation birth knot (0) and the newest step endpoints (K1).
inline void appendCellImpactHistoryKnot(CellImpactHistoryTrack& track, double fluencePerSquareKilometer,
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
inline void evaluateCellImpactHistoryTrackAtArrival(const CellImpactHistoryTrack& track, double arrivalFluence,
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

// Continuous monotonic burial ramp B_now - B(F_arrival) from the cell's arrival-fluence cohort history (falls back to
// legacy scalar floor/ceiling only when a caller manually constructs a catalog without cohort tracks).
[[nodiscard]] inline double evaluateBurialFillForArrivalFluence(const ImpactCraterCatalog& catalog,
                                                                std::uint32_t cellIndex,
                                                                double arrivalFluence) noexcept {
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 1U) {
        double postArrivalBurialMeters = 0.0;
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellImpactHistoryTracks[cellIndex], arrivalFluence,
                                                postArrivalBurialMeters, postArrivalOpticalDepth);
        return postArrivalBurialMeters;
    }
    if (cellIndex >= catalog.cellImpactBurialDepthMeters.size()) {
        return 0.0;
    }
    const double burialDepthMeters = static_cast<double>(catalog.cellImpactBurialDepthMeters[cellIndex]);
    if (!(burialDepthMeters > 0.0)) {
        return 0.0;
    }
    const double ceilingFluence = cellIndex < catalog.cellImpactBurialFluenceCeiling.size()
                                      ? static_cast<double>(catalog.cellImpactBurialFluenceCeiling[cellIndex])
                                      : 0.0;
    const double floorFluence = cellIndex < catalog.cellImpactBurialFluenceFloor.size()
                                    ? static_cast<double>(catalog.cellImpactBurialFluenceFloor[cellIndex])
                                    : 0.0;
    if (arrivalFluence <= floorFluence) {
        return std::min(burialDepthMeters, maximumCumulativeBurialDepthMeters);
    }
    if (arrivalFluence >= ceilingFluence || !(ceilingFluence > floorFluence)) {
        return 0.0;
    }
    const double fraction = (ceilingFluence - arrivalFluence) / (ceilingFluence - floorFluence);
    return std::min(burialDepthMeters * std::clamp(fraction, 0.0, 1.0), maximumCumulativeBurialDepthMeters);
}

// Cohort post-arrival degradation fraction D(F_arrival) = 1 - exp(-Lambda_post(F_arrival)) in [0, 1]: newly arriving
// craters retain full fresh depth even when older crust on the same cell has saturated to D = 1.0 (K1).
[[nodiscard]] inline double evaluateDegradationForArrivalFluence(const ImpactCraterCatalog& catalog,
                                                                 std::uint32_t cellIndex,
                                                                 double arrivalFluence) noexcept {
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 1U) {
        double postArrivalBurialMeters = 0.0;
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellImpactHistoryTracks[cellIndex], arrivalFluence,
                                                postArrivalBurialMeters, postArrivalOpticalDepth);
        if (!(postArrivalOpticalDepth > 0.0)) {
            return 0.0;
        }
        if (postArrivalOpticalDepth >= 40.0) {
            return 1.0;
        }
        return std::clamp(-std::expm1(-postArrivalOpticalDepth), 0.0, 1.0);
    }
    return cellIndex < catalog.cellImpactDegradation.size()
               ? std::clamp(static_cast<double>(catalog.cellImpactDegradation[cellIndex]), 0.0, 1.0)
               : 0.0;
}

// Combined single-lookup cohort burial [m] and degradation fraction D(F_arrival) in [0, 1] (halves knot scans).
inline void evaluateBurialAndDegradationForArrivalFluence(const ImpactCraterCatalog& catalog, std::uint32_t cellIndex,
                                                          double arrivalFluence, double& burialFillMetersOut,
                                                          double& degradationFractionOut) noexcept {
    if (cellIndex < catalog.cellImpactHistoryTracks.size() &&
        catalog.cellImpactHistoryTracks[cellIndex].knotCount >= 1U) {
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellImpactHistoryTracks[cellIndex], arrivalFluence,
                                                burialFillMetersOut, postArrivalOpticalDepth);
        if (!(postArrivalOpticalDepth > 0.0)) {
            degradationFractionOut = 0.0;
        } else if (postArrivalOpticalDepth >= 40.0) {
            degradationFractionOut = 1.0;
        } else {
            degradationFractionOut = std::clamp(-std::expm1(-postArrivalOpticalDepth), 0.0, 1.0);
        }
        return;
    }
    burialFillMetersOut = evaluateBurialFillForArrivalFluence(catalog, cellIndex, arrivalFluence);
    degradationFractionOut = evaluateDegradationForArrivalFluence(catalog, cellIndex, arrivalFluence);
}

// Per-band cohort burial [m] and degradation fraction D(F_arrival) in [0, 1] reflecting band-radius-scaled aeolian
// abrasion and viscoelastic relaxation, falling back seamlessly to overall cellImpactHistoryTracks when unsynchronized.
inline void evaluateBurialAndDegradationForBandArrivalFluence(const ImpactCraterCatalog& catalog,
                                                              std::uint32_t cellIndex, std::uint32_t bandIndex,
                                                              double arrivalFluence, double& burialFillMetersOut,
                                                              double& degradationFractionOut) noexcept {
    if (bandIndex < mesoscaleBandCount && hasCellSynchronizedMesoscaleBandData(catalog, cellIndex) &&
        cellIndex < catalog.cellMesoscaleBandHistoryTracks.size() &&
        catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex].knotCount >= 1U) {
        double postArrivalOpticalDepth = 0.0;
        evaluateCellImpactHistoryTrackAtArrival(catalog.cellMesoscaleBandHistoryTracks[cellIndex][bandIndex],
                                                arrivalFluence, burialFillMetersOut, postArrivalOpticalDepth);
        if (!(postArrivalOpticalDepth > 0.0)) {
            degradationFractionOut = 0.0;
        } else if (postArrivalOpticalDepth >= 40.0) {
            degradationFractionOut = 1.0;
        } else {
            degradationFractionOut = std::clamp(-std::expm1(-postArrivalOpticalDepth), 0.0, 1.0);
        }
        return;
    }
    evaluateBurialAndDegradationForArrivalFluence(catalog, cellIndex, arrivalFluence, burialFillMetersOut,
                                                  degradationFractionOut);
}

inline constexpr double mesoscaleGardeningFadeStartSaturationMultiple = 0.5;
inline constexpr double mesoscaleGardeningHorizonSaturationMultiple = 2.0;
inline constexpr std::uint32_t mesoscaleSlotsPerFluenceBin = 6U;
inline constexpr std::size_t maximumOneRingActiveFluenceBinCount = 32U;

// Smooth C^1 equilibrium impact-gardening retention (Melosh 1989 Ch. 8): fresh craters (elapsedFluence <= 0.5 * F_sat)
// keep 100% fresh depth, aging craters decay smoothly to exact 0.0 at 2.0 * F_sat so fluence-bin retirement is seam-
// and pop-free at any planetary age (K1).
[[nodiscard]] inline double evaluateMesoscaleImpactGardeningRetention(double elapsedFluenceSinceArrival,
                                                                      double saturationFluence) noexcept {
    if (!(elapsedFluenceSinceArrival > 0.0) || !(saturationFluence > 0.0)) {
        return 0.0;
    }
    const double fadeStartFluence = mesoscaleGardeningFadeStartSaturationMultiple * saturationFluence;
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    if (elapsedFluenceSinceArrival <= fadeStartFluence) {
        return 1.0;
    }
    if (elapsedFluenceSinceArrival >= horizonFluence) {
        return 0.0;
    }
    const double normalized = (elapsedFluenceSinceArrival - fadeStartFluence) / (horizonFluence - fadeStartFluence);
    return 1.0 - normalized * normalized * (3.0 - 2.0 * normalized);
}

// Collects the deduplicated active fluence bins across nearestCellIndex and its Voronoi 1-ring for a given surface
// generation and band saturation fluence so every crater centered in the neighborhood is evaluated identically on both
// sides of any Voronoi fluence step.
[[nodiscard]] inline std::uint32_t collectOneRingActiveFluenceBins(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t nearestCellIndex, std::uint32_t generationId, double saturationFluence,
    std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount>& activeBinsOut,
    std::uint32_t bandIndex = mesoscaleBandCount) noexcept {
    std::uint32_t count = 0U;
    if (!(saturationFluence > 0.0) || nearestCellIndex >= surfaceGrid.totalCellCount ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return 0U;
    }
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    const auto insertCellBins = [&](std::uint32_t cellIndex) noexcept {
        if (cellIndex >= surfaceGrid.totalCellCount ||
            readCellSurfaceGenerationId(catalog, cellIndex) != generationId) {
            return;
        }
        const double cellFluence = readCellMesoscaleBandFluence(catalog, cellIndex, bandIndex);
        if (!(cellFluence > 0.0)) {
            return;
        }
        const double minimumActiveFluence = std::max(0.0, cellFluence - horizonFluence);
        const std::uint64_t minimumBin =
            static_cast<std::uint64_t>(std::floor(minimumActiveFluence / saturationFluence));
        const std::uint64_t maximumBin = static_cast<std::uint64_t>(std::floor(cellFluence / saturationFluence));
        for (std::uint64_t binIndex = minimumBin; binIndex <= maximumBin; ++binIndex) {
            bool alreadyPresent = false;
            for (std::uint32_t slot = 0U; slot < count; ++slot) {
                if (activeBinsOut[slot] == binIndex) {
                    alreadyPresent = true;
                    break;
                }
            }
            if (!alreadyPresent && count < maximumOneRingActiveFluenceBinCount) {
                activeBinsOut[count++] = binIndex;
            }
        }
    };

    insertCellBins(nearestCellIndex);
    const std::uint8_t neighborCount =
        std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        insertCellBins(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot]);
    }
    return count;
}

// Exact membership test matching collectOneRingActiveSurfaceGenerations + collectOneRingActiveFluenceBins for a
// single cell's Voronoi 1-ring without building arrays.
[[nodiscard]] inline bool hasOneRingGenerationAndFluenceBin(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                            const ImpactCraterCatalog& catalog,
                                                            std::uint32_t nearestCellIndex,
                                                            std::uint32_t generationIdentifier,
                                                            double saturationFluence, std::uint64_t targetBinIndex,
                                                            std::uint32_t bandIndex = mesoscaleBandCount) noexcept {
    if (!(saturationFluence > 0.0) || nearestCellIndex >= surfaceGrid.totalCellCount ||
        catalog.cellImpactFluencePerSquareKilometer.size() != surfaceGrid.totalCellCount) {
        return false;
    }
    const double horizonFluence = mesoscaleGardeningHorizonSaturationMultiple * saturationFluence;
    const auto cellMatches = [&](std::uint32_t cellIndex) noexcept -> bool {
        if (cellIndex >= surfaceGrid.totalCellCount ||
            readCellSurfaceGenerationId(catalog, cellIndex) != generationIdentifier) {
            return false;
        }
        const double cellFluence = readCellMesoscaleBandFluence(catalog, cellIndex, bandIndex);
        if (!(cellFluence > 0.0)) {
            return false;
        }
        const double minimumActiveFluence = std::max(0.0, cellFluence - horizonFluence);
        const std::uint64_t minimumBin =
            static_cast<std::uint64_t>(std::floor(minimumActiveFluence / saturationFluence));
        const std::uint64_t maximumBin = static_cast<std::uint64_t>(std::floor(cellFluence / saturationFluence));
        return targetBinIndex >= minimumBin && targetBinIndex <= maximumBin;
    };
    if (cellMatches(nearestCellIndex)) {
        return true;
    }
    const std::uint8_t neighborCount =
        std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        if (cellMatches(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot])) {
            return true;
        }
    }
    return false;
}

// Minimal SO(3) rotation mapping fromUnit -> toUnit applied to vectorToRotate (zero trig, zero small-angle dead-zone).
[[nodiscard]] inline core::Vector3Double rotateDirectionMinimal(const core::Vector3Double& fromUnit,
                                                                const core::Vector3Double& toUnit,
                                                                const core::Vector3Double& vectorToRotate) noexcept {
    const core::Vector3Double delta = core::subtractVectors(toUnit, fromUnit);
    const double deltaLengthSquared = core::computeDotProduct(delta, delta);
    if (deltaLengthSquared == 0.0) {
        return vectorToRotate;
    }
    const double cosineAngle = std::clamp(1.0 - 0.5 * deltaLengthSquared, -1.0, 1.0);
    if (cosineAngle < -1.0 + 1.0e-10) {
        // Near-antipodal fallback: 180-degree rotation around an axis orthogonal to fromUnit.
        const core::Vector3Double referenceAxis = std::abs(fromUnit.coordinateX) < 0.9
                                                      ? core::Vector3Double{1.0, 0.0, 0.0}
                                                      : core::Vector3Double{0.0, 1.0, 0.0};
        const core::Vector3Double axis = core::normalizeVector(core::computeCrossProduct(fromUnit, referenceAxis));
        const double axisDot = core::computeDotProduct(axis, vectorToRotate);
        return core::normalizeVector(core::subtractVectors(core::scaleVector(axis, 2.0 * axisDot), vectorToRotate));
    }
    const core::Vector3Double crossAxis = core::computeCrossProduct(fromUnit, toUnit);
    const core::Vector3Double crossProduct = core::computeCrossProduct(crossAxis, vectorToRotate);
    const double axisProjection = core::computeDotProduct(crossAxis, vectorToRotate) / (1.0 + cosineAngle);
    const core::Vector3Double rotated{
        cosineAngle * vectorToRotate.coordinateX + crossProduct.coordinateX + axisProjection * crossAxis.coordinateX,
        cosineAngle * vectorToRotate.coordinateY + crossProduct.coordinateY + axisProjection * crossAxis.coordinateY,
        cosineAngle * vectorToRotate.coordinateZ + crossProduct.coordinateZ + axisProjection * crossAxis.coordinateZ,
    };
    return core::normalizeVector(rotated);
}

// Collects sorted unique solid-crust surface generation identifiers across centerCellIndex and its 1-ring neighbors.
[[nodiscard]] inline std::uint32_t collectOneRingActiveSurfaceGenerations(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t centerCellIndex, std::array<std::uint32_t, 8U>& generationsOut) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (centerCellIndex >= cellCount) {
        return 0U;
    }
    if (catalog.cellSurfaceGenerationId.size() != cellCount) {
        generationsOut[0U] = 0U;
        return 1U;
    }

    std::uint32_t uniqueCount = 0U;
    const auto tryInsertCellGeneration = [&](std::uint32_t cellIndex) noexcept {
        if (cellIndex >= cellCount || cellIndex >= catalog.cellImpactFluencePerSquareKilometer.size() ||
            !(readCellMaximumActiveFluence(catalog, cellIndex) > 0.0)) {
            return;
        }
        const std::uint32_t generation = catalog.cellSurfaceGenerationId[cellIndex];
        for (std::uint32_t existing = 0U; existing < uniqueCount; ++existing) {
            if (generationsOut[existing] == generation) {
                return;
            }
        }
        if (uniqueCount < generationsOut.size()) {
            generationsOut[uniqueCount++] = generation;
        }
    };

    tryInsertCellGeneration(centerCellIndex);
    const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[centerCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
        tryInsertCellGeneration(surfaceGrid.cellNeighborIndices[centerCellIndex][slot]);
    }
    std::sort(generationsOut.begin(), generationsOut.begin() + uniqueCount);
    return uniqueCount;
}

// Tests whether two Voronoi cells share an actual Delaunay edge (required because cellNeighborIndices is populated in
// edge-discovery order rather than cyclic CCW order around each vertex).
[[nodiscard]] inline bool areVoronoiCellsAdjacent(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                  std::uint32_t firstCellIndex,
                                                  std::uint32_t secondCellIndex) noexcept {
    if (firstCellIndex >= surfaceGrid.totalCellCount || secondCellIndex >= surfaceGrid.totalCellCount ||
        firstCellIndex == secondCellIndex) {
        return false;
    }
    const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[firstCellIndex], 6U);
    for (std::uint8_t slot = 0U; slot < degree; ++slot) {
        if (surfaceGrid.cellNeighborIndices[firstCellIndex][slot] == secondCellIndex) {
            return true;
        }
    }
    return false;
}

// Single-owner inverse Lagrangian seed cell selector shared by mapMaterialDirectionToWorldDirection and
// prepareRegionalImpactCraterSet so hoisted gathers preserve exact direct-sampler seed semantics.
[[nodiscard]] inline std::uint32_t resolveMaterialInverseSeedCell(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    std::uint32_t targetGenerationId, std::uint32_t worldHintCellIndex) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (cellCount == 0U) {
        return 0U;
    }
    std::uint32_t currentCell = worldHintCellIndex < cellCount ? worldHintCellIndex : 0U;
    if (readCellSurfaceGenerationId(catalog, currentCell) != targetGenerationId) {
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor < cellCount && readCellSurfaceGenerationId(catalog, neighbor) == targetGenerationId) {
                currentCell = neighbor;
                break;
            }
        }
    }
    return currentCell;
}

// Locates the authoritative enclosing Delaunay triangle for C^0 barycentric interpolation across Voronoi cells,
// delegating directly to locateDelaunayBarycentric so standalone and prelocated samplers agree bit-for-bit.
inline void locateEnclosingDelaunayTriangleFast(const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid,
                                                const core::Vector3Double& unitDirection,
                                                std::uint32_t nearestCellIndex,
                                                std::array<std::uint32_t, 3U>& vertexCellsOut,
                                                std::array<double, 3U>& vertexWeightsOut) noexcept {
    if (!surfaceGrid.hierarchyNodes.empty() && !surfaceGrid.triangles.empty()) {
        const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, unitDirection);
        vertexCellsOut = location.vertexCellIndices;
        vertexWeightsOut = location.barycentricWeights;
        return;
    }

    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (nearestCellIndex < cellCount) {
        const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
        const core::Vector3Double centerVector = surfaceGrid.cellDirections[nearestCellIndex];
        for (std::uint8_t firstSlot = 0U; firstSlot < degree; ++firstSlot) {
            const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[nearestCellIndex][firstSlot];
            for (std::uint8_t secondSlot = static_cast<std::uint8_t>(firstSlot + 1U); secondSlot < degree;
                 ++secondSlot) {
                const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[nearestCellIndex][secondSlot];
                if (!areVoronoiCellsAdjacent(surfaceGrid, firstNeighbor, secondNeighbor)) {
                    continue;
                }
                const core::Vector3Double firstVector = surfaceGrid.cellDirections[firstNeighbor];
                const core::Vector3Double secondVector = surfaceGrid.cellDirections[secondNeighbor];
                const double determinant =
                    core::computeDotProduct(centerVector, core::computeCrossProduct(firstVector, secondVector));
                if (!(std::abs(determinant) > 1.0e-14)) {
                    continue;
                }
                const double sign = determinant >= 0.0 ? 1.0 : -1.0;
                const double volumeCenter =
                    sign * core::computeDotProduct(unitDirection, core::computeCrossProduct(firstVector, secondVector));
                const double volumeFirst =
                    sign *
                    core::computeDotProduct(unitDirection, core::computeCrossProduct(secondVector, centerVector));
                const double volumeSecond =
                    sign * core::computeDotProduct(unitDirection, core::computeCrossProduct(centerVector, firstVector));
                const double tolerance = -1.0e-11 * std::abs(determinant);
                if (volumeCenter >= tolerance && volumeFirst >= tolerance && volumeSecond >= tolerance) {
                    const double weightCenter = std::max(0.0, volumeCenter);
                    const double weightFirst = std::max(0.0, volumeFirst);
                    const double weightSecond = std::max(0.0, volumeSecond);
                    const double weightSum = weightCenter + weightFirst + weightSecond;
                    if (weightSum > 1.0e-18) {
                        const double inverseSum = 1.0 / weightSum;
                        vertexCellsOut = {nearestCellIndex, firstNeighbor, secondNeighbor};
                        vertexWeightsOut = {weightCenter * inverseSum, weightFirst * inverseSum,
                                            weightSecond * inverseSum};
                        return;
                    }
                }
            }
        }
    }

    vertexCellsOut = {nearestCellIndex, nearestCellIndex, nearestCellIndex};
    vertexWeightsOut = {1.0, 0.0, 0.0};
}

// Canonicalizes tiny barycentric weights inside the Delaunay walk tolerance band (|signedVolume| <= 1e-13 ->
// weight <= ~1e-9 at L6) so shared Delaunay edges and vertices never depend on which incident triangle a
// marching locator hint happened to select.
[[nodiscard]] inline std::array<double, 3U> canonicalizeDelaunayBarycentricWeights(
    const std::array<double, 3U>& barycentricWeights) noexcept {
    constexpr double activeBarycentricWeightThreshold = 1.0e-8;
    std::array<double, 3U> canonicalWeights = barycentricWeights;
    double activeWeightSum = 0.0;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (canonicalWeights[corner] <= activeBarycentricWeightThreshold) {
            canonicalWeights[corner] = 0.0;
        } else {
            activeWeightSum += canonicalWeights[corner];
        }
    }
    if (activeWeightSum > 1.0e-12) {
        const double inverseActiveSum = 1.0 / activeWeightSum;
        for (double& weight : canonicalWeights) {
            weight *= inverseActiveSum;
        }
        return canonicalWeights;
    }
    return barycentricWeights;
}

// Forward Lagrangian map on an already-located and canonicalized enclosing Delaunay triangle: preserves exact bitwise
// identity on stationary local plates even when distant plates drift, interpolates barycentrically inside homogeneous
// plates, and applies C^0-continuous minimal SO(3) centroid rotation across mixed-generation remelt seams.
[[nodiscard]] inline core::Vector3Double evaluateWorldToMaterialDirectionForCanonicalTriangle(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex,
    std::uint32_t targetGenerationIdentifier, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins, const std::array<std::uint32_t, 3U>& vertexCells,
    const std::array<double, 3U>& canonicalWeights) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return worldUnitDirection;
    }

    const auto readOrigin = [&](std::uint32_t cellIndex) noexcept -> core::Vector3Double {
        if (preNormalizedOrigins != nullptr && cellIndex < preNormalizedOrigins->size()) {
            return (*preNormalizedOrigins)[cellIndex];
        }
        return readCellMaterialOriginDirection(surfaceGrid, catalog, cellIndex);
    };

    bool hasActiveCorner = false;
    bool allActiveCornersMatchGeneration = true;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        if (!(canonicalWeights[corner] > 0.0)) {
            continue;
        }
        hasActiveCorner = true;
        if (readCellSurfaceGenerationId(catalog, vertexCells[corner]) != targetGenerationIdentifier) {
            allActiveCornersMatchGeneration = false;
        }
    }
    if (hasActiveCorner && allActiveCornersMatchGeneration) {
        bool anyActiveCornerDrifted = false;
        core::Vector3Double blended{};
        for (std::size_t corner = 0U; corner < 3U; ++corner) {
            const double weight = canonicalWeights[corner];
            if (!(weight > 0.0)) {
                continue;
            }
            const std::uint32_t cellIndex = vertexCells[corner];
            const core::Vector3Double& cornerWorld = surfaceGrid.cellDirections[cellIndex];
            const core::Vector3Double cornerOrigin = readOrigin(cellIndex);
            if (cornerOrigin.coordinateX != cornerWorld.coordinateX ||
                cornerOrigin.coordinateY != cornerWorld.coordinateY ||
                cornerOrigin.coordinateZ != cornerWorld.coordinateZ) {
                anyActiveCornerDrifted = true;
            }
            blended.coordinateX += weight * cornerOrigin.coordinateX;
            blended.coordinateY += weight * cornerOrigin.coordinateY;
            blended.coordinateZ += weight * cornerOrigin.coordinateZ;
        }
        if (!anyActiveCornerDrifted) {
            return worldUnitDirection;
        }
        if (core::computeDotProduct(blended, blended) > 1.0e-12) {
            return core::normalizeVector(blended);
        }
    }

    // Mixed-generation boundary triangle with >= 1 active corner in targetGenerationIdentifier: C^0-continuous centroid
    // rotation that converges smoothly to exact edge barycentric interpolation as the mismatched corner's weight -> 0.
    core::Vector3Double weightedWorld{};
    core::Vector3Double weightedOrigin{};
    bool hasMatchingActiveCorner = false;
    bool anyMatchingCornerDrifted = false;
    for (std::size_t corner = 0U; corner < 3U; ++corner) {
        const double weight = canonicalWeights[corner];
        if (!(weight > 0.0) ||
            readCellSurfaceGenerationId(catalog, vertexCells[corner]) != targetGenerationIdentifier) {
            continue;
        }
        const core::Vector3Double& cornerWorld = surfaceGrid.cellDirections[vertexCells[corner]];
        const core::Vector3Double cornerOrigin = readOrigin(vertexCells[corner]);
        if (cornerOrigin.coordinateX != cornerWorld.coordinateX ||
            cornerOrigin.coordinateY != cornerWorld.coordinateY ||
            cornerOrigin.coordinateZ != cornerWorld.coordinateZ) {
            anyMatchingCornerDrifted = true;
        }
        weightedWorld.coordinateX += weight * cornerWorld.coordinateX;
        weightedWorld.coordinateY += weight * cornerWorld.coordinateY;
        weightedWorld.coordinateZ += weight * cornerWorld.coordinateZ;
        weightedOrigin.coordinateX += weight * cornerOrigin.coordinateX;
        weightedOrigin.coordinateY += weight * cornerOrigin.coordinateY;
        weightedOrigin.coordinateZ += weight * cornerOrigin.coordinateZ;
        hasMatchingActiveCorner = true;
    }
    if (hasMatchingActiveCorner) {
        if (!anyMatchingCornerDrifted) {
            return worldUnitDirection;
        }
        const double worldLengthSquared = core::computeDotProduct(weightedWorld, weightedWorld);
        const double originLengthSquared = core::computeDotProduct(weightedOrigin, weightedOrigin);
        if (worldLengthSquared > 1.0e-12 && originLengthSquared > 1.0e-12) {
            const core::Vector3Double worldCentroid =
                core::scaleVector(weightedWorld, 1.0 / std::sqrt(worldLengthSquared));
            const core::Vector3Double originCentroid =
                core::scaleVector(weightedOrigin, 1.0 / std::sqrt(originLengthSquared));
            return rotateDirectionMinimal(worldCentroid, originCentroid, worldUnitDirection);
        }
    }

    // Fallback when targetGenerationIdentifier only appears in nearestCellIndex's 1-ring (not on active triangle
    // corners): anchor deterministically on nearestCellIndex's 1-ring, strictly independent of inactive vertices.
    std::uint32_t anchorCell = cellCount;
    double bestDot = -2.0;
    const auto considerAnchor = [&](std::uint32_t candidateCell) noexcept {
        if (candidateCell >= cellCount ||
            readCellSurfaceGenerationId(catalog, candidateCell) != targetGenerationIdentifier) {
            return;
        }
        const double candidateDot =
            core::computeDotProduct(surfaceGrid.cellDirections[candidateCell], worldUnitDirection);
        if (candidateDot > bestDot || (candidateDot == bestDot && candidateCell < anchorCell)) {
            bestDot = candidateDot;
            anchorCell = candidateCell;
        }
    };
    considerAnchor(nearestCellIndex);
    if (nearestCellIndex < cellCount) {
        const std::uint8_t neighborCount =
            std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            considerAnchor(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot]);
        }
    }
    if (anchorCell < cellCount) {
        return rotateDirectionMinimal(surfaceGrid.cellDirections[anchorCell], readOrigin(anchorCell),
                                      worldUnitDirection);
    }
    return worldUnitDirection;
}

// Forward Lagrangian map: maps current world-space unitDirection to its advected material-origin direction for
// targetGenerationId (exact C^0 barycentric interpolation inside homogeneous plates; minimal rotation across remelt
// seams).
[[nodiscard]] inline core::Vector3Double evaluateWorldToMaterialDirectionForGeneration(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex, std::uint32_t targetGenerationId,
    bool hasMaterialOriginDrift, const std::vector<core::Vector3Double>* preNormalizedOrigins = nullptr,
    const std::array<std::uint32_t, 3U>* preLocatedVertices = nullptr,
    const std::array<double, 3U>* preLocatedWeights = nullptr) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return worldUnitDirection;
    }

    std::array<std::uint32_t, 3U> vertexCells{};
    std::array<double, 3U> barycentricWeights{};
    if (preLocatedVertices != nullptr && preLocatedWeights != nullptr) {
        vertexCells = *preLocatedVertices;
        barycentricWeights = *preLocatedWeights;
    } else {
        locateEnclosingDelaunayTriangleFast(surfaceGrid, worldUnitDirection, nearestCellIndex, vertexCells,
                                            barycentricWeights);
    }

    const std::array<double, 3U> canonicalWeights = canonicalizeDelaunayBarycentricWeights(barycentricWeights);
    return evaluateWorldToMaterialDirectionForCanonicalTriangle(
        surfaceGrid, catalog, worldUnitDirection, nearestCellIndex, targetGenerationId, hasMaterialOriginDrift,
        preNormalizedOrigins, vertexCells, canonicalWeights);
}

// Tile-independent exact inverse Lagrangian map: maps a candidate crater's material-space center back to its exact
// current world-space direction via steepest-ascent in material space + incident Delaunay barycentric inversion.
[[nodiscard]] inline core::Vector3Double mapMaterialDirectionToWorldDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& materialUnitDirection, std::uint32_t targetGenerationId,
    std::uint32_t worldHintCellIndex, bool hasMaterialOriginDrift,
    const std::vector<core::Vector3Double>* preNormalizedOrigins = nullptr) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || cellCount == 0U || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return materialUnitDirection;
    }

    const auto readOrigin = [&](std::uint32_t cellIndex) noexcept -> core::Vector3Double {
        if (preNormalizedOrigins != nullptr && cellIndex < preNormalizedOrigins->size()) {
            return (*preNormalizedOrigins)[cellIndex];
        }
        return readCellMaterialOriginDirection(surfaceGrid, catalog, cellIndex);
    };

    // Seed greedy walk on a cell matching targetGenerationId in the 1-ring around worldHintCellIndex.
    std::uint32_t currentCell =
        resolveMaterialInverseSeedCell(surfaceGrid, catalog, targetGenerationId, worldHintCellIndex);

    double bestDot = core::computeDotProduct(readOrigin(currentCell), materialUnitDirection);
    for (std::uint32_t walkStep = 0U; walkStep < 12U; ++walkStep) {
        std::uint32_t improvedCell = currentCell;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor >= cellCount || readCellSurfaceGenerationId(catalog, neighbor) != targetGenerationId) {
                continue;
            }
            const double neighborDot = core::computeDotProduct(readOrigin(neighbor), materialUnitDirection);
            if (neighborDot > bestDot) {
                bestDot = neighborDot;
                improvedCell = neighbor;
            }
        }
        if (improvedCell == currentCell) {
            break;
        }
        currentCell = improvedCell;
    }

    // Invert the actual enclosing material-space Delaunay triangle incident to currentCell (verifying adjacency
    // because cellNeighborIndices is stored in edge-discovery order rather than cyclic CCW order).
    const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
    const core::Vector3Double originCenter = readOrigin(currentCell);
    for (std::uint8_t firstSlot = 0U; firstSlot < degree; ++firstSlot) {
        const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[currentCell][firstSlot];
        if (firstNeighbor >= cellCount || readCellSurfaceGenerationId(catalog, firstNeighbor) != targetGenerationId) {
            continue;
        }
        for (std::uint8_t secondSlot = static_cast<std::uint8_t>(firstSlot + 1U); secondSlot < degree; ++secondSlot) {
            const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[currentCell][secondSlot];
            if (secondNeighbor >= cellCount ||
                readCellSurfaceGenerationId(catalog, secondNeighbor) != targetGenerationId ||
                !areVoronoiCellsAdjacent(surfaceGrid, firstNeighbor, secondNeighbor)) {
                continue;
            }
            const core::Vector3Double originFirst = readOrigin(firstNeighbor);
            const core::Vector3Double originSecond = readOrigin(secondNeighbor);
            const double determinant =
                core::computeDotProduct(originCenter, core::computeCrossProduct(originFirst, originSecond));
            if (!(std::abs(determinant) > 1.0e-14)) {
                continue;
            }
            const double orientationSign = determinant >= 0.0 ? 1.0 : -1.0;
            const double volumeCenter =
                orientationSign *
                core::computeDotProduct(materialUnitDirection, core::computeCrossProduct(originFirst, originSecond));
            const double volumeFirst =
                orientationSign *
                core::computeDotProduct(materialUnitDirection, core::computeCrossProduct(originSecond, originCenter));
            const double volumeSecond =
                orientationSign *
                core::computeDotProduct(materialUnitDirection, core::computeCrossProduct(originCenter, originFirst));
            const double tolerance = -1.0e-11 * std::abs(determinant);
            if (volumeCenter >= tolerance && volumeFirst >= tolerance && volumeSecond >= tolerance) {
                const double weightCenter = std::max(0.0, volumeCenter);
                const double weightFirst = std::max(0.0, volumeFirst);
                const double weightSecond = std::max(0.0, volumeSecond);
                const double weightSum = weightCenter + weightFirst + weightSecond;
                if (weightSum > 1.0e-18) {
                    const auto& worldCenter = surfaceGrid.cellDirections[currentCell];
                    const auto& worldFirst = surfaceGrid.cellDirections[firstNeighbor];
                    const auto& worldSecond = surfaceGrid.cellDirections[secondNeighbor];
                    const core::Vector3Double worldBlended{
                        weightCenter * worldCenter.coordinateX + weightFirst * worldFirst.coordinateX +
                            weightSecond * worldSecond.coordinateX,
                        weightCenter * worldCenter.coordinateY + weightFirst * worldFirst.coordinateY +
                            weightSecond * worldSecond.coordinateY,
                        weightCenter * worldCenter.coordinateZ + weightFirst * worldFirst.coordinateZ +
                            weightSecond * worldSecond.coordinateZ,
                    };
                    if (core::computeDotProduct(worldBlended, worldBlended) > 1.0e-12) {
                        return core::normalizeVector(worldBlended);
                    }
                }
            }
        }
    }

    return rotateDirectionMinimal(originCenter, surfaceGrid.cellDirections[currentCell], materialUnitDirection);
}

// Smooth barycentric evaluation of permanently baked L_surface impact relief (standalone queries without
// CrustalSurfaceState; engine queries already receive cellBakedImpactReliefMeters through surfaceElevationMeters).
[[nodiscard]] inline double evaluateBakedImpactReliefAtDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& unitDirection) noexcept {
    if (catalog.cellBakedImpactReliefMeters.size() != surfaceGrid.totalCellCount || surfaceGrid.totalCellCount == 0U) {
        return 0.0;
    }
    const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, unitDirection);
    return location.barycentricWeights[0U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[0U]]) +
           location.barycentricWeights[1U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[1U]]) +
           location.barycentricWeights[2U] *
               static_cast<double>(catalog.cellBakedImpactReliefMeters[location.vertexCellIndices[2U]]);
}

} // namespace derivean::simulation::crustalImpacts
