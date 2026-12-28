#pragma once

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "analytical-contouring/schema/AnalyticalConvexSolid.hpp"
#include "analytical-contouring/schema/AnalyticalStratifiedField.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/geometric.hpp>
#include <vector>

namespace derivean::engine::analyticalContouring::detail {

struct SegmentSolidInterval {
    double enterFraction = 0.0;
    double exitFraction = 1.0;
    glm::dvec3 enterUnitNormal{0.0, 1.0, 0.0};
    glm::dvec3 exitUnitNormal{0.0, 1.0, 0.0};
    glm::dvec3 enterAnchorMeters{};
    glm::dvec3 exitAnchorMeters{};
    bool hasEnterNormal = false;
    bool hasExitNormal = false;
};

[[nodiscard]] inline glm::dvec3 normalizeAnalyticalNormal(glm::dvec3 rawNormal) noexcept {
    const double lengthSquared = glm::dot(rawNormal, rawNormal);
    if (!std::isfinite(lengthSquared) || lengthSquared < minimumAnalyticalPlaneNormalLengthSquared) {
        return glm::dvec3{0.0, 1.0, 0.0};
    }
    if (std::abs(lengthSquared - 1.0) <= 1.0e-12) {
        return rawNormal;
    }
    return rawNormal / std::sqrt(lengthSquared);
}

[[nodiscard]] inline bool clipSegmentAgainstConvexSolid(const AnalyticalConvexSolid& convexSolid,
                                                        glm::dvec3 startPointMeters, glm::dvec3 endPointMeters,
                                                        SegmentSolidInterval& clippedInterval) noexcept {
    if (convexSolid.boundaryPlanes.empty()) {
        return false;
    }

    SegmentSolidInterval interval{};
    for (const AnalyticalHalfSpacePlane& plane : convexSolid.boundaryPlanes) {
        const glm::dvec3 unitNormal = normalizeAnalyticalNormal(plane.outwardUnitNormal);
        const double startDistance = glm::dot(unitNormal, startPointMeters - plane.anchorPointMeters);
        const double endDistance = glm::dot(unitNormal, endPointMeters - plane.anchorPointMeters);
        const double deltaDistance = endDistance - startDistance;

        if (std::abs(deltaDistance) <= minimumAnalyticalSegmentSlope) {
            if (startDistance >= 0.0) {
                return false;
            }
            continue;
        }

        const double rootFraction = -startDistance / deltaDistance;
        if (deltaDistance < 0.0) {
            if (rootFraction > interval.enterFraction ||
                (!interval.hasEnterNormal && rootFraction >= interval.enterFraction)) {
                interval.enterFraction = rootFraction;
                interval.enterUnitNormal = unitNormal;
                interval.enterAnchorMeters = plane.anchorPointMeters;
                interval.hasEnterNormal = true;
            }
        } else {
            if (rootFraction < interval.exitFraction ||
                (!interval.hasExitNormal && rootFraction <= interval.exitFraction)) {
                interval.exitFraction = rootFraction;
                interval.exitUnitNormal = unitNormal;
                interval.exitAnchorMeters = plane.anchorPointMeters;
                interval.hasExitNormal = true;
            }
        }

        if (interval.enterFraction >= interval.exitFraction - analyticalIntervalMergeTolerance) {
            return false;
        }
    }

    clippedInterval = interval;
    return interval.exitFraction > interval.enterFraction + analyticalIntervalMergeTolerance;
}

inline void mergeSolidIntervals(std::vector<SegmentSolidInterval>& intervals) {
    if (intervals.size() < 2U) {
        return;
    }
    std::sort(intervals.begin(), intervals.end(),
              [](const SegmentSolidInterval& first, const SegmentSolidInterval& second) noexcept {
                  return first.enterFraction < second.enterFraction;
              });

    std::size_t writeIndex = 0U;
    for (std::size_t readIndex = 1U; readIndex < intervals.size(); ++readIndex) {
        SegmentSolidInterval& active = intervals[writeIndex];
        const SegmentSolidInterval& candidate = intervals[readIndex];
        if (candidate.enterFraction <= active.exitFraction + analyticalIntervalMergeTolerance) {
            if (candidate.exitFraction > active.exitFraction) {
                active.exitFraction = candidate.exitFraction;
                active.exitUnitNormal = candidate.exitUnitNormal;
                active.exitAnchorMeters = candidate.exitAnchorMeters;
                active.hasExitNormal = candidate.hasExitNormal;
            }
        } else {
            ++writeIndex;
            intervals[writeIndex] = candidate;
        }
    }
    intervals.resize(writeIndex + 1U);
}

inline void subtractVoidInterval(std::vector<SegmentSolidInterval>& solidIntervals,
                                 const SegmentSolidInterval& voidInterval,
                                 std::vector<SegmentSolidInterval>& scratchIntervals) {
    scratchIntervals.clear();
    for (const SegmentSolidInterval& solid : solidIntervals) {
        if (voidInterval.exitFraction <= solid.enterFraction + analyticalIntervalMergeTolerance ||
            voidInterval.enterFraction >= solid.exitFraction - analyticalIntervalMergeTolerance) {
            scratchIntervals.push_back(solid);
            continue;
        }
        if (voidInterval.enterFraction > solid.enterFraction + analyticalIntervalMergeTolerance) {
            scratchIntervals.push_back(SegmentSolidInterval{
                .enterFraction = solid.enterFraction,
                .exitFraction = voidInterval.enterFraction,
                .enterUnitNormal = solid.enterUnitNormal,
                .exitUnitNormal = -voidInterval.enterUnitNormal,
                .enterAnchorMeters = solid.enterAnchorMeters,
                .exitAnchorMeters = voidInterval.enterAnchorMeters,
                .hasEnterNormal = solid.hasEnterNormal,
                .hasExitNormal = voidInterval.hasEnterNormal,
            });
        }
        if (voidInterval.exitFraction < solid.exitFraction - analyticalIntervalMergeTolerance) {
            scratchIntervals.push_back(SegmentSolidInterval{
                .enterFraction = voidInterval.exitFraction,
                .exitFraction = solid.exitFraction,
                .enterUnitNormal = -voidInterval.exitUnitNormal,
                .exitUnitNormal = solid.exitUnitNormal,
                .enterAnchorMeters = voidInterval.exitAnchorMeters,
                .exitAnchorMeters = solid.exitAnchorMeters,
                .hasEnterNormal = voidInterval.hasExitNormal,
                .hasExitNormal = solid.hasExitNormal,
            });
        }
    }
    solidIntervals.swap(scratchIntervals);
}

inline void computeSolidIntervalsAlongSegment(const AnalyticalStratifiedField& stratifiedField,
                                              glm::dvec3 startPointMeters, glm::dvec3 endPointMeters,
                                              std::vector<SegmentSolidInterval>& solidIntervals,
                                              std::vector<SegmentSolidInterval>& scratchIntervals) {
    solidIntervals.clear();
    for (const AnalyticalConvexSolid& solidBlock : stratifiedField.solidBlocks) {
        SegmentSolidInterval interval{};
        if (clipSegmentAgainstConvexSolid(solidBlock, startPointMeters, endPointMeters, interval)) {
            solidIntervals.push_back(interval);
        }
    }
    mergeSolidIntervals(solidIntervals);

    for (const AnalyticalConvexSolid& voidCavity : stratifiedField.voidCavities) {
        SegmentSolidInterval voidInterval{};
        if (clipSegmentAgainstConvexSolid(voidCavity, startPointMeters, endPointMeters, voidInterval)) {
            subtractVoidInterval(solidIntervals, voidInterval, scratchIntervals);
            if (solidIntervals.empty()) {
                break;
            }
        }
    }
}

} // namespace derivean::engine::analyticalContouring::detail
