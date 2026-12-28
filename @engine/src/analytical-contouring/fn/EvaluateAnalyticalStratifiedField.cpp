#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "analytical-contouring/fn/InternalAnalyticalTopologyHelpers.hpp"
#include "analytical-contouring/fn/InternalSegmentIntervalOperations.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <numbers>
#include <vector>

namespace derivean::engine::analyticalContouring {
namespace {

[[nodiscard]] bool resolveExactUnperturbedCrossing(const detail::SegmentSolidInterval& interval, bool startIsSolid,
                                                   glm::dvec3 startPointMeters, glm::dvec3 endPointMeters,
                                                   double& crossingFraction, glm::dvec3& crossingUnitNormal) noexcept {
    const bool hasNormal = startIsSolid ? interval.hasExitNormal : interval.hasEnterNormal;
    if (!hasNormal) {
        return false;
    }
    const glm::dvec3 unitNormal =
        detail::normalizeAnalyticalNormal(startIsSolid ? interval.exitUnitNormal : interval.enterUnitNormal);
    const glm::dvec3 planeAnchor = startIsSolid ? interval.exitAnchorMeters : interval.enterAnchorMeters;
    const double startDistance = glm::dot(unitNormal, startPointMeters - planeAnchor);
    const double deltaDistance = glm::dot(unitNormal, endPointMeters - startPointMeters);
    if (std::abs(deltaDistance) > minimumAnalyticalSegmentSlope) {
        crossingFraction = std::clamp(-startDistance / deltaDistance, 0.0, 1.0);
    } else {
        crossingFraction = std::clamp(startIsSolid ? interval.exitFraction : interval.enterFraction, 0.0, 1.0);
    }
    crossingUnitNormal = unitNormal;
    return true;
}

} // namespace

double evaluateAnalyticalPlaneDistanceMeters(const AnalyticalHalfSpacePlane& boundaryPlane,
                                             glm::dvec3 queryPointMeters) noexcept {
    return detail::evaluatePlaneDistanceRaw(boundaryPlane, queryPointMeters);
}

double evaluateAnalyticalConvexSolidDistanceMeters(const AnalyticalConvexSolid& convexSolid,
                                                   glm::dvec3 queryPointMeters) noexcept {
    return detail::evaluateConvexSolidDistanceRaw(convexSolid, queryPointMeters);
}

double evaluateAnalyticalStratifiedSignedDistanceMeters(const AnalyticalStratifiedField& stratifiedField,
                                                        glm::dvec3 queryPointMeters) noexcept {
    const double rawDistanceMeters = detail::evaluateRawStratifiedDistanceMeters(stratifiedField, queryPointMeters);
    if (!std::isfinite(rawDistanceMeters) || std::abs(rawDistanceMeters) > analyticalBoundaryEpsilonMeters) {
        return rawDistanceMeters;
    }

    // Classify boundary ties by topological interior of (union B_k) \ (union V_m) so shared internal bedding seams
    // inside solid rock remain strictly solid (< 0.0) without emitting buried phantom sheets.
    constexpr double probeRadiusMeters = 1.0e-6;
    bool observedSolidProbe = false;
    for (const glm::dvec3& direction : detail::topologicalProbeDirections) {
        const double probeDistanceMeters = detail::evaluateRawStratifiedDistanceMeters(
            stratifiedField, queryPointMeters + probeRadiusMeters * direction);
        if (probeDistanceMeters > analyticalBoundaryEpsilonMeters) {
            return std::max(rawDistanceMeters, 0.0);
        }
        if (probeDistanceMeters < -analyticalBoundaryEpsilonMeters) {
            observedSolidProbe = true;
        }
    }
    if (observedSolidProbe) {
        return detail::estimateTouchingInteriorDepthMeters(stratifiedField, queryPointMeters, -probeRadiusMeters);
    }
    return rawDistanceMeters;
}

glm::dvec3 evaluateAnalyticalStratifiedUnitNormal(const AnalyticalStratifiedField& stratifiedField,
                                                  glm::dvec3 queryPointMeters) noexcept {
    const detail::ClosestSolidSurfaceSample solidSample =
        detail::evaluateUnionSurfaceSample(stratifiedField.solidBlocks, queryPointMeters);
    if (stratifiedField.voidCavities.empty()) {
        return solidSample.outwardUnitNormal;
    }
    const detail::ClosestSolidSurfaceSample voidSample =
        detail::evaluateUnionSurfaceSample(stratifiedField.voidCavities, queryPointMeters);
    if (-voidSample.signedDistanceMeters >= solidSample.signedDistanceMeters) {
        return -voidSample.outwardUnitNormal;
    }
    return solidSample.outwardUnitNormal;
}

dualContouring::HermiteEdgeCrossing intersectSegmentWithAnalyticalStratifiedField(
    const AnalyticalStratifiedField& stratifiedField, glm::dvec3 startPointMeters, glm::dvec3 endPointMeters) {
    const double startDistanceMeters =
        evaluateAnalyticalStratifiedSignedDistanceMeters(stratifiedField, startPointMeters);
    const double endDistanceMeters = evaluateAnalyticalStratifiedSignedDistanceMeters(stratifiedField, endPointMeters);
    const bool startIsSolid = dualContouring::isSignedDistanceSolid(startDistanceMeters);
    if (startIsSolid == dualContouring::isSignedDistanceSolid(endDistanceMeters)) {
        return dualContouring::HermiteEdgeCrossing{};
    }

    thread_local std::vector<detail::SegmentSolidInterval> solidIntervals;
    thread_local std::vector<detail::SegmentSolidInterval> scratchIntervals;
    detail::computeSolidIntervalsAlongSegment(stratifiedField, startPointMeters, endPointMeters, solidIntervals,
                                              scratchIntervals);

    double crossingFraction = 0.5;
    glm::dvec3 crossingUnitNormal{0.0, 1.0, 0.0};

    const auto extractCrossingFromIntervals = [&](const std::vector<detail::SegmentSolidInterval>& intervals,
                                                  double& outFraction, glm::dvec3& outNormal) noexcept {
        if (startIsSolid) {
            for (const detail::SegmentSolidInterval& solid : intervals) {
                if (solid.enterFraction <= analyticalIntervalMergeTolerance) {
                    return resolveExactUnperturbedCrossing(solid, true, startPointMeters, endPointMeters, outFraction,
                                                           outNormal);
                }
            }
        } else {
            for (auto reverseIterator = intervals.rbegin(); reverseIterator != intervals.rend(); ++reverseIterator) {
                if (reverseIterator->exitFraction >= 1.0 - analyticalIntervalMergeTolerance) {
                    return resolveExactUnperturbedCrossing(*reverseIterator, false, startPointMeters, endPointMeters,
                                                           outFraction, outNormal);
                }
            }
        }
        return false;
    };

    bool foundAnalyticalCrossing = extractCrossingFromIntervals(solidIntervals, crossingFraction, crossingUnitNormal);

    // If the segment grazes a shared internal bedding plane, intersect the topological interior across an eight-ray
    // transverse ring around the segment and project the winning outer boundary plane back onto [start, end].
    if (!foundAnalyticalCrossing) {
        const glm::dvec3 segmentDelta = endPointMeters - startPointMeters;
        const double segmentLength = glm::length(segmentDelta);
        if (segmentLength > minimumAnalyticalSegmentSlope) {
            const glm::dvec3 segmentUnit = segmentDelta / segmentLength;
            const glm::dvec3 referenceAxis =
                std::abs(segmentUnit.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{1.0, 0.0, 0.0};
            const glm::dvec3 firstTransverse = glm::normalize(glm::cross(referenceAxis, segmentUnit));
            const glm::dvec3 secondTransverse = glm::cross(segmentUnit, firstTransverse);
            constexpr double transverseOffsetMeters = 1.0e-7;

            double tightestFraction = startIsSolid ? 2.0 : -1.0;
            for (std::size_t rayIndex = 0U; rayIndex < 8U; ++rayIndex) {
                const double angleRadians = (static_cast<double>(rayIndex) + 0.37) * (0.25 * std::numbers::pi);
                const glm::dvec3 offsetMeters = transverseOffsetMeters * (std::cos(angleRadians) * firstTransverse +
                                                                          std::sin(angleRadians) * secondTransverse);
                detail::computeSolidIntervalsAlongSegment(stratifiedField, startPointMeters + offsetMeters,
                                                          endPointMeters + offsetMeters, solidIntervals,
                                                          scratchIntervals);
                double shiftedFraction = 0.5;
                glm::dvec3 shiftedNormal{0.0, 1.0, 0.0};
                if (extractCrossingFromIntervals(solidIntervals, shiftedFraction, shiftedNormal)) {
                    const bool isTighter =
                        startIsSolid ? (shiftedFraction < tightestFraction) : (shiftedFraction > tightestFraction);
                    if (isTighter) {
                        tightestFraction = shiftedFraction;
                        crossingFraction = shiftedFraction;
                        crossingUnitNormal = shiftedNormal;
                        foundAnalyticalCrossing = true;
                    }
                }
            }
        }
    }

    if (!foundAnalyticalCrossing) {
        const double denominator = startDistanceMeters - endDistanceMeters;
        if (std::isfinite(denominator) && std::abs(denominator) > minimumAnalyticalSegmentSlope) {
            crossingFraction = std::clamp(startDistanceMeters / denominator, 0.0, 1.0);
        }
        const glm::dvec3 fallbackPositionMeters =
            startPointMeters + crossingFraction * (endPointMeters - startPointMeters);
        crossingUnitNormal = evaluateAnalyticalStratifiedUnitNormal(stratifiedField, fallbackPositionMeters);
    }

    return dualContouring::HermiteEdgeCrossing{
        .positionMeters = startPointMeters + crossingFraction * (endPointMeters - startPointMeters),
        .unitNormal = crossingUnitNormal,
        .valid = true,
    };
}

} // namespace derivean::engine::analyticalContouring
