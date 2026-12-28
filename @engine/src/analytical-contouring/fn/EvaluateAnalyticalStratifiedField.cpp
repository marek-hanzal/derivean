#include "analytical-contouring/fn/EvaluateAnalyticalStratifiedField.hpp"

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "analytical-contouring/fn/InternalSegmentIntervalOperations.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <limits>
#include <vector>

namespace derivean::engine::analyticalContouring {
namespace {

struct ClosestSolidSurfaceSample {
    double signedDistanceMeters = std::numeric_limits<double>::infinity();
    glm::dvec3 outwardUnitNormal{0.0, 1.0, 0.0};
};

[[nodiscard]] ClosestSolidSurfaceSample evaluateUnionSurfaceSample(const std::vector<AnalyticalConvexSolid>& solids,
                                                                   glm::dvec3 queryPointMeters) noexcept {
    ClosestSolidSurfaceSample bestSample{};
    for (const AnalyticalConvexSolid& solid : solids) {
        double blockDistanceMeters = -std::numeric_limits<double>::infinity();
        glm::dvec3 blockNormal{0.0, 1.0, 0.0};
        for (const AnalyticalHalfSpacePlane& plane : solid.boundaryPlanes) {
            const double planeDistance = evaluateAnalyticalPlaneDistanceMeters(plane, queryPointMeters);
            if (planeDistance > blockDistanceMeters) {
                blockDistanceMeters = planeDistance;
                blockNormal = detail::normalizeAnalyticalNormal(plane.outwardUnitNormal);
            }
        }
        if (blockDistanceMeters < bestSample.signedDistanceMeters) {
            bestSample.signedDistanceMeters = blockDistanceMeters;
            bestSample.outwardUnitNormal = blockNormal;
        }
    }
    return bestSample;
}

} // namespace

double evaluateAnalyticalPlaneDistanceMeters(const AnalyticalHalfSpacePlane& boundaryPlane,
                                             glm::dvec3 queryPointMeters) noexcept {
    const glm::dvec3 unitNormal = detail::normalizeAnalyticalNormal(boundaryPlane.outwardUnitNormal);
    return glm::dot(unitNormal, queryPointMeters - boundaryPlane.anchorPointMeters);
}

double evaluateAnalyticalConvexSolidDistanceMeters(const AnalyticalConvexSolid& convexSolid,
                                                   glm::dvec3 queryPointMeters) noexcept {
    if (convexSolid.boundaryPlanes.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double maximumPlaneDistanceMeters = -std::numeric_limits<double>::infinity();
    for (const AnalyticalHalfSpacePlane& plane : convexSolid.boundaryPlanes) {
        maximumPlaneDistanceMeters =
            std::max(maximumPlaneDistanceMeters, evaluateAnalyticalPlaneDistanceMeters(plane, queryPointMeters));
    }
    return maximumPlaneDistanceMeters;
}

double evaluateAnalyticalStratifiedSignedDistanceMeters(const AnalyticalStratifiedField& stratifiedField,
                                                        glm::dvec3 queryPointMeters) noexcept {
    if (stratifiedField.solidBlocks.empty()) {
        return std::numeric_limits<double>::infinity();
    }
    double solidDistanceMeters = std::numeric_limits<double>::infinity();
    for (const AnalyticalConvexSolid& solidBlock : stratifiedField.solidBlocks) {
        solidDistanceMeters =
            std::min(solidDistanceMeters, evaluateAnalyticalConvexSolidDistanceMeters(solidBlock, queryPointMeters));
    }
    if (stratifiedField.voidCavities.empty()) {
        return solidDistanceMeters;
    }
    double voidUnionDistanceMeters = std::numeric_limits<double>::infinity();
    for (const AnalyticalConvexSolid& voidCavity : stratifiedField.voidCavities) {
        voidUnionDistanceMeters = std::min(voidUnionDistanceMeters,
                                           evaluateAnalyticalConvexSolidDistanceMeters(voidCavity, queryPointMeters));
    }
    return std::max(solidDistanceMeters, -voidUnionDistanceMeters);
}

glm::dvec3 evaluateAnalyticalStratifiedUnitNormal(const AnalyticalStratifiedField& stratifiedField,
                                                  glm::dvec3 queryPointMeters) noexcept {
    const ClosestSolidSurfaceSample solidSample =
        evaluateUnionSurfaceSample(stratifiedField.solidBlocks, queryPointMeters);
    if (stratifiedField.voidCavities.empty()) {
        return solidSample.outwardUnitNormal;
    }
    const ClosestSolidSurfaceSample voidSample =
        evaluateUnionSurfaceSample(stratifiedField.voidCavities, queryPointMeters);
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
    solidIntervals.clear();
    for (const AnalyticalConvexSolid& solidBlock : stratifiedField.solidBlocks) {
        detail::SegmentSolidInterval interval{};
        if (detail::clipSegmentAgainstConvexSolid(solidBlock, startPointMeters, endPointMeters, interval)) {
            solidIntervals.push_back(interval);
        }
    }
    detail::mergeSolidIntervals(solidIntervals);

    for (const AnalyticalConvexSolid& voidCavity : stratifiedField.voidCavities) {
        detail::SegmentSolidInterval voidInterval{};
        if (detail::clipSegmentAgainstConvexSolid(voidCavity, startPointMeters, endPointMeters, voidInterval)) {
            detail::subtractVoidInterval(solidIntervals, voidInterval, scratchIntervals);
            if (solidIntervals.empty()) {
                break;
            }
        }
    }

    double crossingFraction = 0.5;
    glm::dvec3 crossingUnitNormal{0.0, 1.0, 0.0};
    bool foundAnalyticalCrossing = false;

    if (startIsSolid) {
        for (const detail::SegmentSolidInterval& solid : solidIntervals) {
            if (solid.enterFraction <= analyticalIntervalMergeTolerance && solid.hasExitNormal) {
                crossingFraction = std::clamp(solid.exitFraction, 0.0, 1.0);
                crossingUnitNormal = detail::normalizeAnalyticalNormal(solid.exitUnitNormal);
                foundAnalyticalCrossing = true;
                break;
            }
        }
    } else {
        for (auto reverseIterator = solidIntervals.rbegin(); reverseIterator != solidIntervals.rend();
             ++reverseIterator) {
            if (reverseIterator->exitFraction >= 1.0 - analyticalIntervalMergeTolerance &&
                reverseIterator->hasEnterNormal) {
                crossingFraction = std::clamp(reverseIterator->enterFraction, 0.0, 1.0);
                crossingUnitNormal = detail::normalizeAnalyticalNormal(reverseIterator->enterUnitNormal);
                foundAnalyticalCrossing = true;
                break;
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
