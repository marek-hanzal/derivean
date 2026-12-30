// Cohesive owner (257 lines): rank-1 planar shortcut and truncated-SVD/Jacobi QEF solver with cell-box ray clamping.
#include "dual-contouring/fn/SolveQuadricErrorFunction.hpp"

#include "dual-contouring/fn/InternalJacobiEigenDecomposition.hpp"

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <glm/common.hpp>
#include <glm/geometric.hpp>
#include <limits>

namespace derivean::engine::dualContouring {
namespace {

[[nodiscard]] bool isVectorFinite(glm::dvec3 vector) noexcept {
    return std::isfinite(vector.x) && std::isfinite(vector.y) && std::isfinite(vector.z);
}

[[nodiscard]] bool isInsideBounds(glm::dvec3 pointMeters, glm::dvec3 lowerBoundMeters,
                                  glm::dvec3 upperBoundMeters) noexcept {
    return pointMeters.x >= lowerBoundMeters.x && pointMeters.x <= upperBoundMeters.x &&
           pointMeters.y >= lowerBoundMeters.y && pointMeters.y <= upperBoundMeters.y &&
           pointMeters.z >= lowerBoundMeters.z && pointMeters.z <= upperBoundMeters.z;
}

[[nodiscard]] glm::dvec3 multiplyCovarianceMatrix(const QuadricErrorFunction& quadricErrorFunction,
                                                  glm::dvec3 localVector) noexcept {
    return glm::dvec3{
        quadricErrorFunction.covarianceXX * localVector.x + quadricErrorFunction.covarianceXY * localVector.y +
            quadricErrorFunction.covarianceXZ * localVector.z,
        quadricErrorFunction.covarianceXY * localVector.x + quadricErrorFunction.covarianceYY * localVector.y +
            quadricErrorFunction.covarianceYZ * localVector.z,
        quadricErrorFunction.covarianceXZ * localVector.x + quadricErrorFunction.covarianceYZ * localVector.y +
            quadricErrorFunction.covarianceZZ * localVector.z,
    };
}

[[nodiscard]] glm::dvec3 clampRayTowardCellBounds(glm::dvec3 rayStartMeters, glm::dvec3 rayTargetMeters,
                                                  glm::dvec3 lowerBoundMeters, glm::dvec3 upperBoundMeters) noexcept {
    const glm::dvec3 rayDisplacementMeters = rayTargetMeters - rayStartMeters;
    double maximumRayFraction = 1.0;

    for (glm::length_t axisIndex = 0; axisIndex < 3; ++axisIndex) {
        const double axisDisplacement = rayDisplacementMeters[axisIndex];
        if (axisDisplacement > 0.0 && rayTargetMeters[axisIndex] > upperBoundMeters[axisIndex]) {
            const double axisLimit = (upperBoundMeters[axisIndex] - rayStartMeters[axisIndex]) / axisDisplacement;
            maximumRayFraction = std::min(maximumRayFraction, axisLimit);
        } else if (axisDisplacement < 0.0 && rayTargetMeters[axisIndex] < lowerBoundMeters[axisIndex]) {
            const double axisLimit = (lowerBoundMeters[axisIndex] - rayStartMeters[axisIndex]) / axisDisplacement;
            maximumRayFraction = std::min(maximumRayFraction, axisLimit);
        }
    }

    const double clampedFraction = std::clamp(maximumRayFraction, 0.0, 1.0);
    return glm::clamp(rayStartMeters + clampedFraction * rayDisplacementMeters, lowerBoundMeters, upperBoundMeters);
}

} // namespace

QuadricErrorFunction initializeQuadricErrorFunction(glm::dvec3 referenceOriginMeters) noexcept {
    return QuadricErrorFunction{.referenceOriginMeters = referenceOriginMeters};
}

void accumulateQuadricPlane(QuadricErrorFunction& quadricErrorFunction, glm::dvec3 planePointMeters,
                            glm::dvec3 unitPlaneNormal) noexcept {
    if (!isVectorFinite(quadricErrorFunction.referenceOriginMeters) || !isVectorFinite(planePointMeters) ||
        !isVectorFinite(unitPlaneNormal)) {
        return;
    }

    const double normalLengthSquared = glm::dot(unitPlaneNormal, unitPlaneNormal);
    if (!std::isfinite(normalLengthSquared) || normalLengthSquared < minimumHermiteNormalLengthSquared) {
        return;
    }

    const glm::dvec3 normalizedPlaneNormal = unitPlaneNormal / std::sqrt(normalLengthSquared);
    const glm::dvec3 localPointMeters = planePointMeters - quadricErrorFunction.referenceOriginMeters;
    const double planeOffsetMeters = glm::dot(normalizedPlaneNormal, localPointMeters);

    quadricErrorFunction.covarianceXX += normalizedPlaneNormal.x * normalizedPlaneNormal.x;
    quadricErrorFunction.covarianceXY += normalizedPlaneNormal.x * normalizedPlaneNormal.y;
    quadricErrorFunction.covarianceXZ += normalizedPlaneNormal.x * normalizedPlaneNormal.z;
    quadricErrorFunction.covarianceYY += normalizedPlaneNormal.y * normalizedPlaneNormal.y;
    quadricErrorFunction.covarianceYZ += normalizedPlaneNormal.y * normalizedPlaneNormal.z;
    quadricErrorFunction.covarianceZZ += normalizedPlaneNormal.z * normalizedPlaneNormal.z;
    quadricErrorFunction.projectionVector += normalizedPlaneNormal * planeOffsetMeters;
    quadricErrorFunction.offsetSquareSum += planeOffsetMeters * planeOffsetMeters;
    quadricErrorFunction.massPointSumMeters += localPointMeters;
    ++quadricErrorFunction.crossingCount;
}

double evaluateQuadricResidualSquareMeters(const QuadricErrorFunction& quadricErrorFunction,
                                           glm::dvec3 queryPointMeters) noexcept {
    if (quadricErrorFunction.crossingCount == 0U) {
        return 0.0;
    }
    if (!isVectorFinite(queryPointMeters) || !isVectorFinite(quadricErrorFunction.referenceOriginMeters)) {
        return std::numeric_limits<double>::infinity();
    }

    const glm::dvec3 localQueryMeters = queryPointMeters - quadricErrorFunction.referenceOriginMeters;
    const glm::dvec3 covarianceQueryProduct = multiplyCovarianceMatrix(quadricErrorFunction, localQueryMeters);
    const double rawResidual = glm::dot(localQueryMeters, covarianceQueryProduct) -
                               2.0 * glm::dot(quadricErrorFunction.projectionVector, localQueryMeters) +
                               quadricErrorFunction.offsetSquareSum;
    if (!std::isfinite(rawResidual)) {
        return std::numeric_limits<double>::infinity();
    }
    return std::max(0.0, rawResidual);
}

QuadricSolution solveQuadricErrorFunction(const QuadricErrorFunction& quadricErrorFunction,
                                          glm::dvec3 cellMinimumMeters, glm::dvec3 cellMaximumMeters,
                                          double relativeSingularValueThreshold, bool clampToCellBounds) noexcept {
    const glm::dvec3 lowerBoundMeters = glm::min(cellMinimumMeters, cellMaximumMeters);
    const glm::dvec3 upperBoundMeters = glm::max(cellMinimumMeters, cellMaximumMeters);
    const glm::dvec3 cellCenterMeters = 0.5 * (lowerBoundMeters + upperBoundMeters);

    if (quadricErrorFunction.crossingCount == 0U) {
        return QuadricSolution{
            .positionMeters = cellCenterMeters,
            .residualErrorSquareMeters = 0.0,
            .effectiveRank = 0U,
            .clampedToCellBounds = false,
        };
    }

    const double inverseCrossingCount = 1.0 / static_cast<double>(quadricErrorFunction.crossingCount);
    const glm::dvec3 massPointLocalMeters = quadricErrorFunction.massPointSumMeters * inverseCrossingCount;
    const glm::dvec3 massPointWorldMeters = quadricErrorFunction.referenceOriginMeters + massPointLocalMeters;
    const glm::dvec3 shiftedRightHandSide =
        quadricErrorFunction.projectionVector - multiplyCovarianceMatrix(quadricErrorFunction, massPointLocalMeters);

    const double sanitizedThreshold =
        (std::isfinite(relativeSingularValueThreshold) && relativeSingularValueThreshold >= 0.0)
            ? relativeSingularValueThreshold
            : defaultQuadricRelativeSingularValueThreshold;
    const double thresholdSquared = sanitizedThreshold * sanitizedThreshold;

    glm::dvec3 localOffsetMeters{};
    std::uint8_t effectiveRank = 0U;
    bool usedPlanarRankOneShortcut = false;

    // Exact rank-1 planar fast path: for positive-semidefinite A, trace(A) - lambda1 = lambda2 + lambda3 >= lambda2.
    // Two power iterations + eigenvector residual check mathematically certify rank-1 planar cells without Jacobi.
    const double matrixTrace =
        quadricErrorFunction.covarianceXX + quadricErrorFunction.covarianceYY + quadricErrorFunction.covarianceZZ;
    if (std::isfinite(matrixTrace) && matrixTrace > minimumQuadricEigenvalueFloor) {
        glm::dvec3 seedColumn{};
        if (quadricErrorFunction.covarianceXX >= quadricErrorFunction.covarianceYY &&
            quadricErrorFunction.covarianceXX >= quadricErrorFunction.covarianceZZ) {
            seedColumn = {quadricErrorFunction.covarianceXX, quadricErrorFunction.covarianceXY,
                          quadricErrorFunction.covarianceXZ};
        } else if (quadricErrorFunction.covarianceYY >= quadricErrorFunction.covarianceZZ) {
            seedColumn = {quadricErrorFunction.covarianceXY, quadricErrorFunction.covarianceYY,
                          quadricErrorFunction.covarianceYZ};
        } else {
            seedColumn = {quadricErrorFunction.covarianceXZ, quadricErrorFunction.covarianceYZ,
                          quadricErrorFunction.covarianceZZ};
        }
        const double seedLengthSquared = glm::dot(seedColumn, seedColumn);
        if (seedLengthSquared > 1.0e-24) {
            glm::dvec3 candidateEigenvector = seedColumn / std::sqrt(seedLengthSquared);
            const glm::dvec3 firstProduct = multiplyCovarianceMatrix(quadricErrorFunction, candidateEigenvector);
            const double firstLengthSquared = glm::dot(firstProduct, firstProduct);
            if (firstLengthSquared > 1.0e-24) {
                candidateEigenvector = firstProduct / std::sqrt(firstLengthSquared);
                const glm::dvec3 secondProduct = multiplyCovarianceMatrix(quadricErrorFunction, candidateEigenvector);
                const double rayleighEigenvalue = glm::dot(candidateEigenvector, secondProduct);
                const glm::dvec3 eigenResidual = secondProduct - rayleighEigenvalue * candidateEigenvector;
                const double eigenvalueCutoff =
                    std::max(thresholdSquared * rayleighEigenvalue, minimumQuadricEigenvalueFloor);
                const double remainingTraceBound = matrixTrace - rayleighEigenvalue;
                if (rayleighEigenvalue > eigenvalueCutoff && remainingTraceBound >= -1.0e-12 * matrixTrace &&
                    remainingTraceBound <= 0.90 * eigenvalueCutoff &&
                    glm::dot(eigenResidual, eigenResidual) <= 1.0e-22 * rayleighEigenvalue * rayleighEigenvalue) {
                    localOffsetMeters = (glm::dot(candidateEigenvector, shiftedRightHandSide) / rayleighEigenvalue) *
                                        candidateEigenvector;
                    effectiveRank = 1U;
                    usedPlanarRankOneShortcut = true;
                }
            }
        }
    }

    if (!usedPlanarRankOneShortcut) {
        const detail::SymmetricEigenDecomposition decomposition =
            detail::decomposeSymmetricCovariance(quadricErrorFunction);
        const double maximumEigenvalue =
            std::max({0.0, decomposition.eigenvalues[0], decomposition.eigenvalues[1], decomposition.eigenvalues[2]});
        const double eigenvalueCutoff = std::max(thresholdSquared * maximumEigenvalue, minimumQuadricEigenvalueFloor);

        for (std::size_t modeIndex = 0U; modeIndex < 3U; ++modeIndex) {
            const double eigenvalue = decomposition.eigenvalues[modeIndex];
            if (eigenvalue > eigenvalueCutoff) {
                const glm::dvec3 eigenvector = decomposition.eigenvectors[modeIndex];
                localOffsetMeters += (glm::dot(eigenvector, shiftedRightHandSide) / eigenvalue) * eigenvector;
                ++effectiveRank;
            }
        }
    }

    const glm::dvec3 boundedMassPointMeters =
        isVectorFinite(massPointWorldMeters)
            ? (clampToCellBounds ? glm::clamp(massPointWorldMeters, lowerBoundMeters, upperBoundMeters)
                                 : massPointWorldMeters)
            : cellCenterMeters;

    const glm::dvec3 unclampedPositionMeters = massPointWorldMeters + localOffsetMeters;
    glm::dvec3 selectedPositionMeters = unclampedPositionMeters;
    bool clampedToCellBounds = false;

    if (!isVectorFinite(unclampedPositionMeters)) {
        selectedPositionMeters = boundedMassPointMeters;
        clampedToCellBounds = clampToCellBounds;
    } else if (clampToCellBounds && !isInsideBounds(unclampedPositionMeters, lowerBoundMeters, upperBoundMeters)) {
        clampedToCellBounds = true;
        const glm::dvec3 rayClampedCandidateMeters = clampRayTowardCellBounds(
            boundedMassPointMeters, unclampedPositionMeters, lowerBoundMeters, upperBoundMeters);
        const glm::dvec3 boxClampedCandidateMeters =
            glm::clamp(unclampedPositionMeters, lowerBoundMeters, upperBoundMeters);
        double bestResidual = evaluateQuadricResidualSquareMeters(quadricErrorFunction, boundedMassPointMeters);
        selectedPositionMeters = boundedMassPointMeters;
        if (isVectorFinite(rayClampedCandidateMeters)) {
            const double rayClampedResidual =
                evaluateQuadricResidualSquareMeters(quadricErrorFunction, rayClampedCandidateMeters);
            if (rayClampedResidual <= bestResidual) {
                bestResidual = rayClampedResidual;
                selectedPositionMeters = rayClampedCandidateMeters;
            }
        }
        if (isVectorFinite(boxClampedCandidateMeters)) {
            const double boxClampedResidual =
                evaluateQuadricResidualSquareMeters(quadricErrorFunction, boxClampedCandidateMeters);
            if (boxClampedResidual < bestResidual) {
                selectedPositionMeters = boxClampedCandidateMeters;
            }
        }
    }

    if (clampToCellBounds) {
        selectedPositionMeters = glm::clamp(selectedPositionMeters, lowerBoundMeters, upperBoundMeters);
    }

    return QuadricSolution{
        .positionMeters = selectedPositionMeters,
        .residualErrorSquareMeters = evaluateQuadricResidualSquareMeters(quadricErrorFunction, selectedPositionMeters),
        .effectiveRank = effectiveRank,
        .clampedToCellBounds = clampedToCellBounds,
    };
}

} // namespace derivean::engine::dualContouring
