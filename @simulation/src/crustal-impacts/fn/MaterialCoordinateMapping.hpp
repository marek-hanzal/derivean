// Cohesive material-bound impact coordinate mapping & monotonic arrival-fluence cohort history header (~635 lines):
// owns minimal SO(3) rotations, 1-ring surface generation enumeration, forward/inverse Lagrangian maps, exact
// post-arrival burial & unclamped degradation optical-depth cohort queries (K1), and baked relief sampling.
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
    std::array<std::uint64_t, maximumOneRingActiveFluenceBinCount>& activeBinsOut) noexcept {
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
        const double cellFluence = static_cast<double>(catalog.cellImpactFluencePerSquareKilometer[cellIndex]);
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
            !(catalog.cellImpactFluencePerSquareKilometer[cellIndex] > 0.0F)) {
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

// Forward Lagrangian map: maps current world-space unitDirection to its advected material-origin direction for
// targetGenerationId (exact C^0 barycentric interpolation inside homogeneous plates; minimal rotation across remelt
// seams).
[[nodiscard]] inline core::Vector3Double evaluateWorldToMaterialDirectionForGeneration(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& worldUnitDirection, std::uint32_t nearestCellIndex, std::uint32_t targetGenerationId,
    bool hasMaterialOriginDrift) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return worldUnitDirection;
    }

    const auto location = world::voronoiSphere::locateDelaunayBarycentric(surfaceGrid, worldUnitDirection);
    const bool allVerticesMatchGeneration =
        readCellSurfaceGenerationId(catalog, location.vertexCellIndices[0U]) == targetGenerationId &&
        readCellSurfaceGenerationId(catalog, location.vertexCellIndices[1U]) == targetGenerationId &&
        readCellSurfaceGenerationId(catalog, location.vertexCellIndices[2U]) == targetGenerationId;
    if (allVerticesMatchGeneration) {
        const core::Vector3Double origin0 =
            readCellMaterialOriginDirection(surfaceGrid, catalog, location.vertexCellIndices[0U]);
        const core::Vector3Double origin1 =
            readCellMaterialOriginDirection(surfaceGrid, catalog, location.vertexCellIndices[1U]);
        const core::Vector3Double origin2 =
            readCellMaterialOriginDirection(surfaceGrid, catalog, location.vertexCellIndices[2U]);
        const core::Vector3Double blended{
            location.barycentricWeights[0U] * origin0.coordinateX +
                location.barycentricWeights[1U] * origin1.coordinateX +
                location.barycentricWeights[2U] * origin2.coordinateX,
            location.barycentricWeights[0U] * origin0.coordinateY +
                location.barycentricWeights[1U] * origin1.coordinateY +
                location.barycentricWeights[2U] * origin2.coordinateY,
            location.barycentricWeights[0U] * origin0.coordinateZ +
                location.barycentricWeights[1U] * origin1.coordinateZ +
                location.barycentricWeights[2U] * origin2.coordinateZ,
        };
        if (core::computeDotProduct(blended, blended) > 1.0e-12) {
            return core::normalizeVector(blended);
        }
    }

    // Remelt boundary triangle: anchor on the nearest cell in the 1-ring matching targetGenerationId.
    std::uint32_t anchorCell = cellCount;
    double bestDot = -2.0;
    const auto considerAnchor = [&](std::uint32_t candidateCell) noexcept {
        if (candidateCell >= cellCount || readCellSurfaceGenerationId(catalog, candidateCell) != targetGenerationId) {
            return;
        }
        const double candidateDot =
            core::computeDotProduct(surfaceGrid.cellDirections[candidateCell], worldUnitDirection);
        if (candidateDot > bestDot) {
            bestDot = candidateDot;
            anchorCell = candidateCell;
        }
    };
    considerAnchor(nearestCellIndex);
    for (std::uint32_t vertexCell : location.vertexCellIndices) {
        considerAnchor(vertexCell);
    }
    if (nearestCellIndex < cellCount) {
        const std::uint8_t neighborCount =
            std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[nearestCellIndex], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            considerAnchor(surfaceGrid.cellNeighborIndices[nearestCellIndex][slot]);
        }
    }
    if (anchorCell < cellCount) {
        return rotateDirectionMinimal(surfaceGrid.cellDirections[anchorCell],
                                      readCellMaterialOriginDirection(surfaceGrid, catalog, anchorCell),
                                      worldUnitDirection);
    }
    return worldUnitDirection;
}

// Tile-independent exact inverse Lagrangian map: maps a candidate crater's material-space center back to its exact
// current world-space direction via steepest-ascent in material space + incident Delaunay barycentric inversion.
[[nodiscard]] inline core::Vector3Double mapMaterialDirectionToWorldDirection(
    const world::voronoiSphere::VoronoiSphereGrid& surfaceGrid, const ImpactCraterCatalog& catalog,
    const core::Vector3Double& materialUnitDirection, std::uint32_t targetGenerationId,
    std::uint32_t worldHintCellIndex, bool hasMaterialOriginDrift) noexcept {
    const std::uint32_t cellCount = surfaceGrid.totalCellCount;
    if (!hasMaterialOriginDrift || cellCount == 0U || catalog.cellMaterialOriginX.size() != cellCount ||
        catalog.cellMaterialOriginY.size() != cellCount || catalog.cellMaterialOriginZ.size() != cellCount) {
        return materialUnitDirection;
    }

    // Seed greedy walk on a cell matching targetGenerationId in the 1-ring around worldHintCellIndex.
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

    double bestDot = core::computeDotProduct(readCellMaterialOriginDirection(surfaceGrid, catalog, currentCell),
                                             materialUnitDirection);
    for (std::uint32_t walkStep = 0U; walkStep < 12U; ++walkStep) {
        std::uint32_t improvedCell = currentCell;
        const std::uint8_t neighborCount = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
        for (std::uint8_t slot = 0U; slot < neighborCount; ++slot) {
            const std::uint32_t neighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
            if (neighbor >= cellCount || readCellSurfaceGenerationId(catalog, neighbor) != targetGenerationId) {
                continue;
            }
            const double neighborDot = core::computeDotProduct(
                readCellMaterialOriginDirection(surfaceGrid, catalog, neighbor), materialUnitDirection);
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

    // Invert the enclosing material-space Delaunay triangle incident to currentCell.
    const std::uint8_t degree = std::min<std::uint8_t>(surfaceGrid.cellPolygonVertexCounts[currentCell], 6U);
    const core::Vector3Double originCenter = readCellMaterialOriginDirection(surfaceGrid, catalog, currentCell);
    for (std::uint8_t slot = 0U; slot < degree; ++slot) {
        const std::uint32_t firstNeighbor = surfaceGrid.cellNeighborIndices[currentCell][slot];
        const std::uint32_t secondNeighbor = surfaceGrid.cellNeighborIndices[currentCell][(slot + 1U) % degree];
        if (firstNeighbor >= cellCount || secondNeighbor >= cellCount ||
            readCellSurfaceGenerationId(catalog, firstNeighbor) != targetGenerationId ||
            readCellSurfaceGenerationId(catalog, secondNeighbor) != targetGenerationId) {
            continue;
        }
        const core::Vector3Double originFirst = readCellMaterialOriginDirection(surfaceGrid, catalog, firstNeighbor);
        const core::Vector3Double originSecond = readCellMaterialOriginDirection(surfaceGrid, catalog, secondNeighbor);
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
