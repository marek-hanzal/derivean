#pragma once

#include "dual-contouring/constant/DualContouringConstants.hpp"
#include "dual-contouring/schema/DualContouringGridSpecification.hpp"
#include "dual-contouring/schema/HermiteEdgeCrossing.hpp"
#include "dual-contouring/schema/HermiteSampledGrid.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::dualContouring {
namespace detail {

template <typename SignedDistanceEvaluator, typename UnitNormalEvaluator>
[[nodiscard]] HermiteEdgeCrossing sampleSingleHermiteEdgeCrossing(
    glm::dvec3 startPositionMeters, glm::dvec3 endPositionMeters, double startSignedDistanceMeters,
    double endSignedDistanceMeters, double cellSpacingMeters, const SignedDistanceEvaluator& evaluateSignedDistance,
    const UnitNormalEvaluator& evaluateUnitNormal, std::uint32_t bisectionIterations) {
    const bool startIsSolid = isSignedDistanceSolid(startSignedDistanceMeters);
    if (startIsSolid == isSignedDistanceSolid(endSignedDistanceMeters)) {
        return HermiteEdgeCrossing{};
    }

    double lowerFraction = 0.0;
    double upperFraction = 1.0;
    double lowerDistanceMeters = startSignedDistanceMeters;
    double upperDistanceMeters = endSignedDistanceMeters;

    for (std::uint32_t iterationIndex = 0U; iterationIndex < bisectionIterations; ++iterationIndex) {
        const double midpointFraction = 0.5 * (lowerFraction + upperFraction);
        const glm::dvec3 midpointMeters =
            startPositionMeters + midpointFraction * (endPositionMeters - startPositionMeters);
        const double midpointDistanceMeters = static_cast<double>(evaluateSignedDistance(midpointMeters));
        if (isSignedDistanceSolid(midpointDistanceMeters) == startIsSolid) {
            lowerFraction = midpointFraction;
            lowerDistanceMeters = midpointDistanceMeters;
        } else {
            upperFraction = midpointFraction;
            upperDistanceMeters = midpointDistanceMeters;
        }
    }

    double crossingFraction = 0.5 * (lowerFraction + upperFraction);
    const double bracketDifferenceMeters = lowerDistanceMeters - upperDistanceMeters;
    if (std::isfinite(bracketDifferenceMeters) && std::abs(bracketDifferenceMeters) > 1.0e-15) {
        const double linearFraction =
            lowerFraction + (lowerDistanceMeters / bracketDifferenceMeters) * (upperFraction - lowerFraction);
        if (std::isfinite(linearFraction)) {
            crossingFraction = std::clamp(linearFraction, lowerFraction, upperFraction);
        }
    }

    const glm::dvec3 crossingPositionMeters =
        startPositionMeters + crossingFraction * (endPositionMeters - startPositionMeters);
    glm::dvec3 sampledNormal = static_cast<glm::dvec3>(evaluateUnitNormal(crossingPositionMeters));
    double normalLengthSquared = glm::dot(sampledNormal, sampledNormal);

    if (!std::isfinite(normalLengthSquared) || normalLengthSquared < minimumHermiteNormalLengthSquared) {
        const double finiteDifferenceStepMeters = std::max(cellSpacingMeters * 1.0e-4, 1.0e-7);
        const double gradientX =
            static_cast<double>(
                evaluateSignedDistance(crossingPositionMeters + glm::dvec3{finiteDifferenceStepMeters, 0.0, 0.0})) -
            static_cast<double>(
                evaluateSignedDistance(crossingPositionMeters - glm::dvec3{finiteDifferenceStepMeters, 0.0, 0.0}));
        const double gradientY =
            static_cast<double>(
                evaluateSignedDistance(crossingPositionMeters + glm::dvec3{0.0, finiteDifferenceStepMeters, 0.0})) -
            static_cast<double>(
                evaluateSignedDistance(crossingPositionMeters - glm::dvec3{0.0, finiteDifferenceStepMeters, 0.0}));
        const double gradientZ =
            static_cast<double>(
                evaluateSignedDistance(crossingPositionMeters + glm::dvec3{0.0, 0.0, finiteDifferenceStepMeters})) -
            static_cast<double>(
                evaluateSignedDistance(crossingPositionMeters - glm::dvec3{0.0, 0.0, finiteDifferenceStepMeters}));
        sampledNormal = glm::dvec3{gradientX, gradientY, gradientZ};
        normalLengthSquared = glm::dot(sampledNormal, sampledNormal);
    }

    glm::dvec3 unitNormal{0.0, 1.0, 0.0};
    if (std::isfinite(normalLengthSquared) && normalLengthSquared >= minimumHermiteNormalLengthSquared) {
        unitNormal = sampledNormal / std::sqrt(normalLengthSquared);
    } else {
        const glm::dvec3 edgeDirection = glm::normalize(endPositionMeters - startPositionMeters);
        unitNormal = startIsSolid ? edgeDirection : -edgeDirection;
    }

    return HermiteEdgeCrossing{
        .positionMeters = crossingPositionMeters,
        .unitNormal = unitNormal,
        .valid = true,
    };
}

} // namespace detail

// Sample a signed distance field and outward unit normals onto a regular Hermite grid with bisection root refinement
// (Ju et al. 2002).
template <typename SignedDistanceEvaluator, typename UnitNormalEvaluator>
[[nodiscard]] HermiteSampledGrid sampleHermiteScalarField(
    const DualContouringGridSpecification& specification, const SignedDistanceEvaluator& evaluateSignedDistance,
    const UnitNormalEvaluator& evaluateUnitNormal,
    std::uint32_t bisectionIterations = defaultHermiteBisectionIterations) {
    HermiteSampledGrid sampledGrid{.specification = specification};
    if (specification.cellCountX == 0U || specification.cellCountY == 0U || specification.cellCountZ == 0U ||
        !(specification.cellSpacingMeters > 0.0) || !std::isfinite(specification.cellSpacingMeters)) {
        return sampledGrid;
    }

    const std::uint32_t cornerCountX = specification.cellCountX + 1U;
    const std::uint32_t cornerCountY = specification.cellCountY + 1U;
    const std::uint32_t cornerCountZ = specification.cellCountZ + 1U;

    sampledGrid.cornerSignedDistancesMeters.resize(computeCornerCount(specification));
    sampledGrid.edgeCrossingsAlongX.resize(computeEdgeAlongXCount(specification));
    sampledGrid.edgeCrossingsAlongY.resize(computeEdgeAlongYCount(specification));
    sampledGrid.edgeCrossingsAlongZ.resize(computeEdgeAlongZCount(specification));

    for (std::uint32_t cornerIndexZ = 0U; cornerIndexZ < cornerCountZ; ++cornerIndexZ) {
        for (std::uint32_t cornerIndexY = 0U; cornerIndexY < cornerCountY; ++cornerIndexY) {
            for (std::uint32_t cornerIndexX = 0U; cornerIndexX < cornerCountX; ++cornerIndexX) {
                const glm::dvec3 cornerPositionMeters =
                    computeCornerPositionMeters(specification, cornerIndexX, cornerIndexY, cornerIndexZ);
                const std::size_t cornerLinearIndex =
                    computeCornerLinearIndex(specification, cornerIndexX, cornerIndexY, cornerIndexZ);
                sampledGrid.cornerSignedDistancesMeters[cornerLinearIndex] =
                    static_cast<double>(evaluateSignedDistance(cornerPositionMeters));
            }
        }
    }

    const auto sampleEdgeBetween = [&](std::uint32_t startCornerX, std::uint32_t startCornerY,
                                       std::uint32_t startCornerZ, std::uint32_t endCornerX, std::uint32_t endCornerY,
                                       std::uint32_t endCornerZ) {
        const double startDistance = sampledGrid.cornerSignedDistancesMeters[computeCornerLinearIndex(
            specification, startCornerX, startCornerY, startCornerZ)];
        const double endDistance = sampledGrid.cornerSignedDistancesMeters[computeCornerLinearIndex(
            specification, endCornerX, endCornerY, endCornerZ)];
        if (isSignedDistanceSolid(startDistance) == isSignedDistanceSolid(endDistance)) {
            return HermiteEdgeCrossing{};
        }
        return detail::sampleSingleHermiteEdgeCrossing(
            computeCornerPositionMeters(specification, startCornerX, startCornerY, startCornerZ),
            computeCornerPositionMeters(specification, endCornerX, endCornerY, endCornerZ), startDistance, endDistance,
            specification.cellSpacingMeters, evaluateSignedDistance, evaluateUnitNormal, bisectionIterations);
    };

    for (std::uint32_t cornerIndexZ = 0U; cornerIndexZ < cornerCountZ; ++cornerIndexZ) {
        for (std::uint32_t cornerIndexY = 0U; cornerIndexY < cornerCountY; ++cornerIndexY) {
            for (std::uint32_t cornerIndexX = 0U; cornerIndexX < cornerCountX; ++cornerIndexX) {
                if (cornerIndexX < specification.cellCountX) {
                    const std::size_t edgeIndex =
                        computeEdgeAlongXLinearIndex(specification, cornerIndexX, cornerIndexY, cornerIndexZ);
                    sampledGrid.edgeCrossingsAlongX[edgeIndex] = sampleEdgeBetween(
                        cornerIndexX, cornerIndexY, cornerIndexZ, cornerIndexX + 1U, cornerIndexY, cornerIndexZ);
                }
                if (cornerIndexY < specification.cellCountY) {
                    const std::size_t edgeIndex =
                        computeEdgeAlongYLinearIndex(specification, cornerIndexX, cornerIndexY, cornerIndexZ);
                    sampledGrid.edgeCrossingsAlongY[edgeIndex] = sampleEdgeBetween(
                        cornerIndexX, cornerIndexY, cornerIndexZ, cornerIndexX, cornerIndexY + 1U, cornerIndexZ);
                }
                if (cornerIndexZ < specification.cellCountZ) {
                    const std::size_t edgeIndex =
                        computeEdgeAlongZLinearIndex(specification, cornerIndexX, cornerIndexY, cornerIndexZ);
                    sampledGrid.edgeCrossingsAlongZ[edgeIndex] = sampleEdgeBetween(
                        cornerIndexX, cornerIndexY, cornerIndexZ, cornerIndexX, cornerIndexY, cornerIndexZ + 1U);
                }
            }
        }
    }

    return sampledGrid;
}

} // namespace derivean::engine::dualContouring
