#pragma once

#include "breakline-meshlets/constant/BreaklineMeshletConstants.hpp"
#include "breakline-meshlets/schema/SymmetricQuadricMatrix.hpp"

#include <algorithm>
#include <cmath>
#include <glm/geometric.hpp>
#include <glm/vec3.hpp>

namespace derivean::engine::breaklineMeshlets {

// Construct one weighted Garland and Heckbert (1997, section 4) fundamental error quadric K_p = w * p * p^T
// for plane dot(unitNormal, localPosition) + planeOffset = 0 relative to the tile anchor.
[[nodiscard]] inline SymmetricQuadricMatrix buildPlaneFundamentalQuadric(glm::dvec3 unitNormal,
                                                                         glm::dvec3 localPointMeters,
                                                                         double weight = 1.0) noexcept {
    const double normalLengthSquared = glm::dot(unitNormal, unitNormal);
    if (!(weight > 0.0) || !std::isfinite(weight) || !std::isfinite(normalLengthSquared) ||
        normalLengthSquared < 1.0e-18) {
        return SymmetricQuadricMatrix{};
    }
    const glm::dvec3 normalizedNormal = unitNormal / std::sqrt(normalLengthSquared);
    const double planeOffsetMeters = -glm::dot(normalizedNormal, localPointMeters);
    const double normalX = normalizedNormal.x;
    const double normalY = normalizedNormal.y;
    const double normalZ = normalizedNormal.z;

    return SymmetricQuadricMatrix{
        .element00 = weight * normalX * normalX,
        .element01 = weight * normalX * normalY,
        .element02 = weight * normalX * normalZ,
        .element03 = weight * normalX * planeOffsetMeters,
        .element11 = weight * normalY * normalY,
        .element12 = weight * normalY * normalZ,
        .element13 = weight * normalY * planeOffsetMeters,
        .element22 = weight * normalZ * normalZ,
        .element23 = weight * normalZ * planeOffsetMeters,
        .element33 = weight * planeOffsetMeters * planeOffsetMeters,
    };
}

[[nodiscard]] inline SymmetricQuadricMatrix addQuadricMatrices(const SymmetricQuadricMatrix& first,
                                                               const SymmetricQuadricMatrix& second) noexcept {
    return SymmetricQuadricMatrix{
        .element00 = first.element00 + second.element00,
        .element01 = first.element01 + second.element01,
        .element02 = first.element02 + second.element02,
        .element03 = first.element03 + second.element03,
        .element11 = first.element11 + second.element11,
        .element12 = first.element12 + second.element12,
        .element13 = first.element13 + second.element13,
        .element22 = first.element22 + second.element22,
        .element23 = first.element23 + second.element23,
        .element33 = first.element33 + second.element33,
    };
}

// Evaluate v^T Q v in square meters for homogeneous point [localPosition, 1]^T (Garland and Heckbert 1997, section 4).
[[nodiscard]] inline double evaluateQuadricErrorSquareMeters(const SymmetricQuadricMatrix& quadric,
                                                             glm::dvec3 localPositionMeters) noexcept {
    const double coordinateX = localPositionMeters.x;
    const double coordinateY = localPositionMeters.y;
    const double coordinateZ = localPositionMeters.z;
    const double rawError =
        quadric.element00 * coordinateX * coordinateX + 2.0 * quadric.element01 * coordinateX * coordinateY +
        2.0 * quadric.element02 * coordinateX * coordinateZ + 2.0 * quadric.element03 * coordinateX +
        quadric.element11 * coordinateY * coordinateY + 2.0 * quadric.element12 * coordinateY * coordinateZ +
        2.0 * quadric.element13 * coordinateY + quadric.element22 * coordinateZ * coordinateZ +
        2.0 * quadric.element23 * coordinateZ + quadric.element33;
    return std::isfinite(rawError) ? std::max(0.0, rawError) : 1.0e30;
}

// Solve the Garland and Heckbert (1997, section 4) optimal contraction target via 3x3 cofactor inversion with fallback
// to the minimum-error candidate among the two endpoints and their midpoint.
[[nodiscard]] inline glm::dvec3 solveOptimalQuadricPosition(const SymmetricQuadricMatrix& quadric,
                                                            glm::dvec3 firstEndpointLocalMeters,
                                                            glm::dvec3 secondEndpointLocalMeters,
                                                            double& minimumErrorSquareMeters) noexcept {
    const double cofactor00 = quadric.element11 * quadric.element22 - quadric.element12 * quadric.element12;
    const double cofactor01 = quadric.element02 * quadric.element12 - quadric.element01 * quadric.element22;
    const double cofactor02 = quadric.element01 * quadric.element12 - quadric.element02 * quadric.element11;
    const double cofactor11 = quadric.element00 * quadric.element22 - quadric.element02 * quadric.element02;
    const double cofactor12 = quadric.element02 * quadric.element01 - quadric.element00 * quadric.element12;
    const double cofactor22 = quadric.element00 * quadric.element11 - quadric.element01 * quadric.element01;

    const double determinant =
        quadric.element00 * cofactor00 + quadric.element01 * cofactor01 + quadric.element02 * cofactor02;
    const double matrixScale =
        std::max({1.0, std::abs(quadric.element00), std::abs(quadric.element11), std::abs(quadric.element22)});

    const glm::dvec3 midpointLocalMeters = 0.5 * (firstEndpointLocalMeters + secondEndpointLocalMeters);
    glm::dvec3 bestPositionMeters = firstEndpointLocalMeters;
    double bestErrorSquareMeters = evaluateQuadricErrorSquareMeters(quadric, firstEndpointLocalMeters);

    const double secondErrorSquareMeters = evaluateQuadricErrorSquareMeters(quadric, secondEndpointLocalMeters);
    if (secondErrorSquareMeters < bestErrorSquareMeters) {
        bestErrorSquareMeters = secondErrorSquareMeters;
        bestPositionMeters = secondEndpointLocalMeters;
    }
    const double midpointErrorSquareMeters = evaluateQuadricErrorSquareMeters(quadric, midpointLocalMeters);
    if (midpointErrorSquareMeters < bestErrorSquareMeters) {
        bestErrorSquareMeters = midpointErrorSquareMeters;
        bestPositionMeters = midpointLocalMeters;
    }

    if (std::isfinite(determinant) &&
        std::abs(determinant) > minimumQuadricMatrixDeterminant * matrixScale * matrixScale * matrixScale) {
        const double inverseDeterminant = -1.0 / determinant;
        const glm::dvec3 solvedPositionMeters{
            inverseDeterminant *
                (cofactor00 * quadric.element03 + cofactor01 * quadric.element13 + cofactor02 * quadric.element23),
            inverseDeterminant *
                (cofactor01 * quadric.element03 + cofactor11 * quadric.element13 + cofactor12 * quadric.element23),
            inverseDeterminant *
                (cofactor02 * quadric.element03 + cofactor12 * quadric.element13 + cofactor22 * quadric.element23),
        };
        const glm::dvec3 localLowerBound = glm::min(firstEndpointLocalMeters, secondEndpointLocalMeters);
        const glm::dvec3 localUpperBound = glm::max(firstEndpointLocalMeters, secondEndpointLocalMeters);
        const glm::dvec3 boundingMargin = 0.5 * (localUpperBound - localLowerBound) + glm::dvec3{1.0, 4.0, 1.0};
        const bool insideLocalBox = std::isfinite(solvedPositionMeters.x) && std::isfinite(solvedPositionMeters.y) &&
                                    std::isfinite(solvedPositionMeters.z) &&
                                    solvedPositionMeters.x >= localLowerBound.x - boundingMargin.x &&
                                    solvedPositionMeters.x <= localUpperBound.x + boundingMargin.x &&
                                    solvedPositionMeters.y >= localLowerBound.y - boundingMargin.y &&
                                    solvedPositionMeters.y <= localUpperBound.y + boundingMargin.y &&
                                    solvedPositionMeters.z >= localLowerBound.z - boundingMargin.z &&
                                    solvedPositionMeters.z <= localUpperBound.z + boundingMargin.z;
        if (insideLocalBox) {
            const double solvedErrorSquareMeters = evaluateQuadricErrorSquareMeters(quadric, solvedPositionMeters);
            if (solvedErrorSquareMeters <= bestErrorSquareMeters) {
                bestErrorSquareMeters = solvedErrorSquareMeters;
                bestPositionMeters = solvedPositionMeters;
            }
        }
    }

    minimumErrorSquareMeters = bestErrorSquareMeters;
    return bestPositionMeters;
}

} // namespace derivean::engine::breaklineMeshlets
