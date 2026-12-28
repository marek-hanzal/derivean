#include "analytical-contouring/fn/SolveAnalyticalPlaneQuadric.hpp"

#include "analytical-contouring/constant/AnalyticalContouringConstants.hpp"
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <glm/geometric.hpp>

namespace derivean::engine::analyticalContouring {

void accumulateWeightedAnalyticalPlane(dualContouring::QuadricErrorFunction& quadricErrorFunction,
                                       const AnalyticalHalfSpacePlane& boundaryPlane) noexcept {
    if (!(boundaryPlane.constraintWeight > 0.0) || !std::isfinite(boundaryPlane.constraintWeight)) {
        return;
    }
    const double normalLengthSquared = glm::dot(boundaryPlane.outwardUnitNormal, boundaryPlane.outwardUnitNormal);
    if (!std::isfinite(normalLengthSquared) || normalLengthSquared < minimumAnalyticalPlaneNormalLengthSquared) {
        return;
    }
    const glm::dvec3 unitNormal = boundaryPlane.outwardUnitNormal / std::sqrt(normalLengthSquared);
    const glm::dvec3 localPointMeters = boundaryPlane.anchorPointMeters - quadricErrorFunction.referenceOriginMeters;
    const double planeOffsetMeters = glm::dot(unitNormal, localPointMeters);
    const double weight = boundaryPlane.constraintWeight;

    quadricErrorFunction.covarianceXX += weight * unitNormal.x * unitNormal.x;
    quadricErrorFunction.covarianceXY += weight * unitNormal.x * unitNormal.y;
    quadricErrorFunction.covarianceXZ += weight * unitNormal.x * unitNormal.z;
    quadricErrorFunction.covarianceYY += weight * unitNormal.y * unitNormal.y;
    quadricErrorFunction.covarianceYZ += weight * unitNormal.y * unitNormal.z;
    quadricErrorFunction.covarianceZZ += weight * unitNormal.z * unitNormal.z;
    quadricErrorFunction.projectionVector += (weight * planeOffsetMeters) * unitNormal;
    quadricErrorFunction.offsetSquareSum += weight * planeOffsetMeters * planeOffsetMeters;
    quadricErrorFunction.massPointSumMeters += localPointMeters;
    ++quadricErrorFunction.crossingCount;
}

dualContouring::QuadricSolution solveAnalyticalPlaneQuadric(std::span<const AnalyticalHalfSpacePlane> boundaryPlanes,
                                                            glm::dvec3 cellMinimumMeters, glm::dvec3 cellMaximumMeters,
                                                            double relativeSingularValueThreshold,
                                                            bool clampToCellBounds) noexcept {
    const glm::dvec3 cellCenterMeters = 0.5 * (cellMinimumMeters + cellMaximumMeters);
    dualContouring::QuadricErrorFunction quadricErrorFunction =
        dualContouring::initializeQuadricErrorFunction(cellCenterMeters);
    for (const AnalyticalHalfSpacePlane& plane : boundaryPlanes) {
        if (std::abs(plane.constraintWeight - 1.0) <= 1.0e-12) {
            dualContouring::accumulateQuadricPlane(quadricErrorFunction, plane.anchorPointMeters,
                                                   plane.outwardUnitNormal);
        } else {
            accumulateWeightedAnalyticalPlane(quadricErrorFunction, plane);
        }
    }
    return dualContouring::solveQuadricErrorFunction(quadricErrorFunction, cellMinimumMeters, cellMaximumMeters,
                                                     relativeSingularValueThreshold, clampToCellBounds);
}

AnalyticalStratifiedField buildStratifiedWallAnalyticalField(
    const breaklineMeshlets::CompiledStratigraphicShellBlock& shellBlock, glm::dvec3 wallOriginMeters,
    glm::dvec3 wallOutwardUnitNormal, double wallHalfWidthMeters, double wallBackingDepthMeters) {
    AnalyticalStratifiedField field{};
    const std::uint32_t clampedHorizonCount =
        std::min(shellBlock.horizonCount, breaklineMeshlets::maximumStratigraphicShellHorizons);
    if (clampedHorizonCount == 0U || !(wallHalfWidthMeters > 0.0) || !(wallBackingDepthMeters > 0.0)) {
        return field;
    }

    const double wallNormalLength = glm::length(wallOutwardUnitNormal);
    const glm::dvec3 outwardWallNormal =
        wallNormalLength > 1.0e-9 ? (wallOutwardUnitNormal / wallNormalLength) : glm::dvec3{1.0, 0.0, 0.0};
    const glm::dvec3 referenceAxis =
        std::abs(outwardWallNormal.y) < 0.9 ? glm::dvec3{0.0, 1.0, 0.0} : glm::dvec3{0.0, 0.0, 1.0};
    const glm::dvec3 lateralTangentUnit = glm::normalize(glm::cross(referenceAxis, outwardWallNormal));

    const double referenceOriginEastMeters = static_cast<double>(shellBlock.referenceOriginAndDipGradients.x);
    const double referenceOriginSouthMeters = static_cast<double>(shellBlock.referenceOriginAndDipGradients.y);
    const double beddingDipGradientEast = static_cast<double>(shellBlock.referenceOriginAndDipGradients.z);
    const double beddingDipGradientSouth = static_cast<double>(shellBlock.referenceOriginAndDipGradients.w);
    const glm::dvec3 beddingPlaneUpNormal =
        glm::normalize(glm::dvec3{beddingDipGradientEast, 1.0, beddingDipGradientSouth});

    field.solidBlocks.reserve(clampedHorizonCount);
    for (std::uint32_t horizonIndex = 0U; horizonIndex < clampedHorizonCount; ++horizonIndex) {
        const breaklineMeshlets::StratigraphicHorizonRecord& horizon = shellBlock.horizons[horizonIndex];
        const double bottomElevationMeters = static_cast<double>(horizon.elevationRecessionAndCementation.x);
        const double topElevationMeters = static_cast<double>(horizon.elevationRecessionAndCementation.y);
        const double recessionOffsetMeters =
            std::max(0.0, static_cast<double>(horizon.elevationRecessionAndCementation.z));
        if (!(topElevationMeters > bottomElevationMeters)) {
            continue;
        }

        const glm::dvec3 frontFaceAnchorMeters = wallOriginMeters - recessionOffsetMeters * outwardWallNormal;
        const glm::dvec3 backFaceAnchorMeters = wallOriginMeters - wallBackingDepthMeters * outwardWallNormal;
        const glm::dvec3 topBeddingAnchorMeters{referenceOriginEastMeters, topElevationMeters,
                                                referenceOriginSouthMeters};
        const glm::dvec3 bottomBeddingAnchorMeters{referenceOriginEastMeters, bottomElevationMeters,
                                                   referenceOriginSouthMeters};

        AnalyticalConvexSolid horizonBlock{};
        horizonBlock.boundaryPlanes = {
            AnalyticalHalfSpacePlane{.anchorPointMeters = frontFaceAnchorMeters,
                                     .outwardUnitNormal = outwardWallNormal},
            AnalyticalHalfSpacePlane{.anchorPointMeters = backFaceAnchorMeters,
                                     .outwardUnitNormal = -outwardWallNormal},
            AnalyticalHalfSpacePlane{.anchorPointMeters = topBeddingAnchorMeters,
                                     .outwardUnitNormal = beddingPlaneUpNormal},
            AnalyticalHalfSpacePlane{.anchorPointMeters = bottomBeddingAnchorMeters,
                                     .outwardUnitNormal = -beddingPlaneUpNormal},
            AnalyticalHalfSpacePlane{.anchorPointMeters = wallOriginMeters + wallHalfWidthMeters * lateralTangentUnit,
                                     .outwardUnitNormal = lateralTangentUnit},
            AnalyticalHalfSpacePlane{.anchorPointMeters = wallOriginMeters - wallHalfWidthMeters * lateralTangentUnit,
                                     .outwardUnitNormal = -lateralTangentUnit},
        };
        field.solidBlocks.push_back(std::move(horizonBlock));
    }

    return field;
}

} // namespace derivean::engine::analyticalContouring
